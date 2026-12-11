#!/usr/bin/env python
"""
Merge PRISM secondary screen into the GDSC2 Step C inputs.

    13_merge_prism.py [--label-norm zscore] [--out-name GDSC2_PRISM]

Queueable:
    script: 13_merge_prism.py
    args: --label-norm zscore

WHY. GDSC2's LDO split holds out whole drugs, and GDSC2 has only 287 of them --
about 41 per fold. Tuned tree ensembles, Step C, and a 20x larger gene list all
failed to beat the naive floor there, while the same models beat it easily on
LPO/LCO. The bottleneck is the drug axis, not the model. PRISM adds 1,130 drugs
GDSC2 does not have.

THREE JOINS, ALL VERIFIED 2026-11-26.

  cell   PRISM depmap_id (ACH-...) -> cellosaurus_id (CVCL_...)
         via meta/cellosaurus.txt: an `AC   CVCL_x` line paired with the
         `DR   DepMap; ACH-x` line of the same entry. 1,907 pairs, and 98% of
         PRISM's 480 cell lines map.

  drug   PRISM broad_id (BRD-...) -> pubchem_cid
         via the Repurposing Hub sample annotation. PRISM itself carries no
         PubChem id and GDSC2 is keyed on pubchem_id, so without this bridge
         the same compound enters twice under two keys -- and a scaffold LDO
         split would then put it in train AND test. That is leakage, not a
         rounding error. 1,281 of 1,502 PRISM drugs get an id.

  label  both sides use AUC, but NOT the same quantity:
             GDSC2  mean 0.895  sd 0.153  max 1.551
             PRISM  mean 0.957  sd 0.282  max 4.889
         Same mean, 1.8x the spread. Pooling them raw lets PRISM's variance
         dominate the loss. --label-norm decides what to do about it.

CHOICES THIS MAKES, AND WHY.

* Drug features are Morgan fingerprints, not ChemBERTa. drevalpy ships
  ChemBERTa embeddings for GDSC2's drugs only; PRISM's 1,130 new drugs have
  none. Computing one representation for all drugs from SMILES is the only way
  to keep the two sides comparable. SMILES coverage is 100% on the PRISM side.
* Where a drug appears in both, GDSC2's measurement wins and the PRISM rows are
  dropped. Keeping both would put two different assays' readings on the same
  (cell, drug) pair.
* Cell lines are NOT restricted to the 344-line intersection. GDSC2 rows keep
  all 1,010 cell lines; PRISM rows are limited to cells that have features. The
  result is a sparser matrix with full GDSC2 coverage plus PRISM's drug breadth.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(os.environ.get("DRP_ROOT", str(Path.home() / "drp")))
PRISM = ROOT / "data" / "raw" / "prism"
DREVAL = ROOT / "data" / "drevalpy"
PARAMS = "secondary-screen-dose-response-curve-parameters.csv"


def load_ach2cvcl(path: Path) -> dict[str, str]:
    """ACH -> CVCL from a Cellosaurus flat file."""
    out, ac = {}, None
    with path.open(errors="replace") as f:
        for ln in f:
            if ln.startswith("AC   "):
                ac = ln[5:].strip()
            elif ln.startswith("DR   DepMap;") and ac:
                out[ln.split(";")[1].strip()] = ac
            elif ln.startswith("//"):
                ac = None
    return out


def load_broad2cid(path: Path) -> dict[str, str]:
    """broad_id -> pubchem_cid from the Repurposing Hub sample annotation.

    The header is on line 10; lines 1-9 are `!Source`-style comments. One
    broad_id appears once per batch/purity, so the table must be de-duplicated
    or the later merge multiplies rows.
    """
    hub = pd.read_csv(path, sep="\t", skiprows=9, dtype=str,
                      usecols=["broad_id", "pubchem_cid"])
    hub = hub.dropna(subset=["broad_id", "pubchem_cid"]).drop_duplicates("broad_id")
    return dict(zip(hub.broad_id, hub.pubchem_cid))


def clean_smiles(raw: str) -> str:
    """PRISM repeats the same SMILES inside one cell, comma separated.

        "NCC(=O)Nc1ccc...F, NCC(=O)Nc1ccc...F, NCC(=O)Nc1ccc...F"

    RDKit rejects that outright -- 635 of 1,377 drugs parsed as None and every
    one of them would have been handed an all-zero fingerprint, i.e. become
    indistinguishable from each other. A standard SMILES never contains a
    comma, so the first token is the molecule. 615 of the 635 repeat the exact
    same string; the remaining 20 differ (salt or isomer forms), and taking the
    first is the same rule either way.
    """
    if not raw:
        return ""
    return raw.split(",")[0].strip()


def morgan(smiles: list[str], n_bits: int = 2048) -> np.ndarray:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import rdFingerprintGenerator
    RDLogger.DisableLog("rdApp.*")
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=n_bits)
    rows, bad = [], 0
    for smi in smiles:
        mol = Chem.MolFromSmiles(smi) if smi else None
        if mol is None:
            rows.append(np.zeros(n_bits, np.float32)); bad += 1
        else:
            rows.append(np.asarray(gen.GetFingerprintAsNumPy(mol), np.float32))
    if bad:
        print(f"  [warn] RDKit 가 파싱하지 못한 SMILES {bad}개 — 0 벡터로 채움")
    return np.vstack(rows)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out-name", default="GDSC2_PRISM")
    ap.add_argument("--gene-list", default="landmark_genes_reduced")
    ap.add_argument("--label-norm", default="zscore", choices=["none", "zscore"],
                    help="none: 원본 AUC 그대로 (03 의 dataset 효과항과 함께 쓸 때). "
                         "zscore: 데이터셋별 표준화 — 분산 차이까지 맞춘다 (기본)")
    ap.add_argument("--n-bits", type=int, default=2048)
    ap.add_argument("--hub", type=Path, default=None,
                    help="Repurposing Hub sample annotation (기본: prism/ 안에서 자동 탐색)")
    args = ap.parse_args()

    hub_path = args.hub or next(iter(sorted(PRISM.glob("repo-sample-annotation-*.txt"))), None)
    for p in (PRISM / PARAMS, DREVAL / "meta" / "cellosaurus.txt", DREVAL / "GDSC2" / "GDSC2.csv"):
        if not p.is_file():
            sys.exit(f"없음: {p}")
    if hub_path is None or not hub_path.is_file():
        sys.exit(f"Repurposing Hub 주석 파일이 {PRISM} 에 없다 (repo-sample-annotation-*.txt)")

    # ---- joins ---------------------------------------------------------
    print("매핑 테이블")
    ach2cvcl = load_ach2cvcl(DREVAL / "meta" / "cellosaurus.txt")
    b2cid = load_broad2cid(hub_path)
    print(f"  ACH→CVCL {len(ach2cvcl):,} · broad_id→pubchem_cid {len(b2cid):,}")

    # ---- PRISM ---------------------------------------------------------
    pr = pd.read_csv(PRISM / PARAMS, low_memory=False,
                     usecols=["broad_id", "depmap_id", "auc", "smiles"])
    n0 = len(pr)
    pr["cell_id"] = pr.depmap_id.map(ach2cvcl)
    pr["drug_id"] = pr.broad_id.map(b2cid)
    pr = pr.dropna(subset=["cell_id", "drug_id", "auc", "smiles"])
    print(f"\nPRISM  {n0:,}행 → 매핑 후 {len(pr):,}행 "
          f"(약물 {pr.drug_id.nunique():,} · 세포주 {pr.cell_id.nunique()})")
    # Repeated (cell, drug) rows come from multiple screens/batches; average.
    smi = pr.groupby("drug_id").smiles.first()
    pr = pr.groupby(["cell_id", "drug_id"], as_index=False).auc.mean()
    pr["dataset"] = "PRISM"

    # ---- GDSC2 ---------------------------------------------------------
    gd = pd.read_csv(DREVAL / "GDSC2" / "GDSC2.csv", low_memory=False,
                     dtype={"pubchem_id": str},
                     usecols=["cellosaurus_id", "pubchem_id", "AUC_curvecurator"])
    gd = gd.rename(columns={"cellosaurus_id": "cell_id", "pubchem_id": "drug_id",
                            "AUC_curvecurator": "auc"}).dropna(subset=["auc"])
    gd = gd.groupby(["cell_id", "drug_id"], as_index=False).auc.mean()
    gd["dataset"] = "GDSC2"
    gsmi = pd.read_csv(DREVAL / "GDSC2" / "drug_smiles.csv", dtype={"pubchem_id": str})
    gsmi = gsmi.dropna(subset=["canonical_smiles"]).drop_duplicates("pubchem_id")
    gsmi = dict(zip(gsmi.pubchem_id, gsmi.canonical_smiles.astype(str)))
    print(f"GDSC2  {len(gd):,}쌍 (약물 {gd.drug_id.nunique():,} · 세포주 {gd.cell_id.nunique():,})")

    # ---- overlap: GDSC2 wins -------------------------------------------
    both = set(gd.drug_id) & set(pr.drug_id)
    pr = pr[~pr.drug_id.isin(both)]
    print(f"\n겹치는 약물 {len(both)}개 — PRISM 쪽 행을 버린다 (같은 쌍에 두 assay 값을 섞지 않는다)")

    # ---- cell features gate --------------------------------------------
    expr = pd.read_csv(DREVAL / "GDSC2" / "gene_expression.csv")
    feat_cols = [c for c in expr.columns if c not in {"cellosaurus_id", "cell_line_name"}]
    if args.gene_list.lower() != "all":
        gl = DREVAL / "meta" / "gene_lists" / f"{args.gene_list}.csv"
        if gl.is_file():
            g = pd.read_csv(gl)
            col = "Symbol" if "Symbol" in g.columns else g.columns[-1]
            want = [str(x) for x in g[col].dropna().unique()]
            sel = [c for c in want if c in feat_cols]
            print(f"유전자 목록 {args.gene_list}: {len(sel)}/{len(want)} 존재")
            feat_cols = sel or feat_cols
    cell = (expr.assign(cell_id=expr.cellosaurus_id.astype(str))
                .groupby("cell_id")[feat_cols].mean())
    have_feat = set(cell.index)

    merged = pd.concat([gd, pr], ignore_index=True)
    before = len(merged)
    merged = merged[merged.cell_id.isin(have_feat)]
    print(f"\n피처 있는 세포주로 제한: {before:,} → {len(merged):,}쌍")

    # ---- label ----------------------------------------------------------
    if args.label_norm == "zscore":
        # Per-dataset standardisation. Without it PRISM's 1.8x spread dominates
        # the squared error and the model mostly learns which assay a row is from.
        stats = merged.groupby("dataset").auc.agg(["mean", "std"])
        print("\n라벨 표준화 (데이터셋별)")
        print(stats.to_string().replace("\n", "\n  "))
        merged["auc_raw"] = merged.auc
        merged["auc"] = merged.apply(
            lambda r: (r.auc - stats.loc[r.dataset, "mean"]) / stats.loc[r.dataset, "std"], axis=1)
    else:
        print("\n라벨 원본 유지 — 03 의 dataset 효과항과 함께 써야 한다")

    # ---- features --------------------------------------------------------
    cell = cell.loc[sorted(set(merged.cell_id))]   # after the drug filter
    sd = cell.std(axis=0).replace(0, 1.0)
    cell_std = (cell - cell.mean(axis=0)) / sd
    cell_std = cell_std.fillna(0.0)

    # A drug with no SMILES cannot get a fingerprint, so it would share an
    # all-zero vector with every other such drug -- indistinguishable to the
    # model, and collapsed into one group by the scaffold split. Drop them
    # rather than carry dead rows.
    all_drugs = sorted(set(merged.drug_id))
    no_smiles = [d for d in all_drugs if not (gsmi.get(d) or smi.get(d))]
    if no_smiles:
        lost = int(merged.drug_id.isin(no_smiles).sum())
        print(f"\nSMILES 없는 약물 {len(no_smiles)}개 제외 — {lost:,}쌍 함께 제거")
        merged = merged[~merged.drug_id.isin(no_smiles)]
    drugs = sorted(set(merged.drug_id))
    raw_smiles = [gsmi.get(d) or smi.get(d) or "" for d in drugs]
    multi = sum(1 for s in raw_smiles if "," in s)
    smiles = [clean_smiles(s) for s in raw_smiles]
    n_smi = sum(1 for s in smiles if s)
    print(f"\n약물 {len(drugs):,} · SMILES {n_smi}/{len(drugs)} ({n_smi/len(drugs)*100:.1f}%)"
          f"  · 쉼표 반복 정리 {multi}건")
    Xd = morgan(smiles, args.n_bits)
    # An all-zero fingerprint means the molecule was not parsed; those drugs are
    # mutually indistinguishable and would corrupt both training and the
    # scaffold split. Fail loudly rather than write them out.
    zero = int((Xd.sum(axis=1) == 0).sum())
    if zero:
        have = [d for d, s in zip(drugs, smiles) if s]
        print(f"  [FAIL] 지문이 전부 0 인 약물 {zero}개 — 서로 구별되지 않는다")
        sys.exit("SMILES 파싱 실패가 남아 있다. 위 경고를 해결하기 전에는 쓰지 말 것.")

    # ---- write ------------------------------------------------------------
    out = ROOT / "data" / "processed" / args.out_name
    out.mkdir(parents=True, exist_ok=True)
    merged.to_parquet(out / "pairs.parquet", index=False)
    np.savez_compressed(out / "cell_feat.npz",
                        X=cell_std.to_numpy(np.float32),
                        ids=np.array(list(cell_std.index), dtype=object))
    np.savez_compressed(out / "drug_feat.npz", X=Xd.astype(np.float32),
                        ids=np.array(drugs, dtype=object),
                        smiles=np.array(smiles, dtype=object))

    per_ds = merged.groupby("dataset").agg(
        pairs=("auc", "size"), drugs=("drug_id", "nunique"), cells=("cell_id", "nunique"))
    manifest = {
        "out_name": args.out_name, "label": "AUC", "label_norm": args.label_norm,
        "drug_features": f"morgan{args.n_bits}", "gene_list": args.gene_list,
        "n_pairs": int(len(merged)), "n_cells": int(cell_std.shape[0]),
        "n_drugs": len(drugs), "cell_dim": int(cell_std.shape[1]), "drug_dim": int(Xd.shape[1]),
        "smiles_coverage": f"{n_smi}/{len(drugs)}",
        "smiles_comma_cleaned": multi,
        "per_dataset": per_ds.to_dict("index"),
        "drugs_dropped_as_duplicate": len(both),
        "drugs_dropped_no_smiles": len(no_smiles),
    }
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2))
    print(f"\nwrote {out}/")
    print(json.dumps(manifest, indent=2, ensure_ascii=False))
    print(f"\n다음:\n  07_multiseed_stepc.sh {args.out_name} LDO 10 --scaffold-ldo")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
