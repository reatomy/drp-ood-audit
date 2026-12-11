#!/usr/bin/env python
"""
Turn a drevalpy dataset into the three files 03_train_meanfx.py expects.

    06_prepare_stepc_data.py GDSC2

Writes to $DRP_ROOT/data/processed/<DATASET>/
    pairs.parquet   cell_id, drug_id, auc, ic50, tissue
    cell_feat.npz   X (n_cells, Dc) float32, ids
    drug_feat.npz   X (n_drugs, Dd) float32, ids, smiles

Queueable from anywhere, so every option is space-separated and uses only
characters jobd's argument validator accepts:

    script: 06_prepare_stepc_data.py
    args: GDSC2 --drug-features chemberta --gene-list landmark_genes

Choices this makes, and why:

* Label is AUC_curvecurator, not IC50. GDSC IC50 is frequently extrapolated
  past the tested concentration range, which breaks comparability across
  platforms; IC50 is carried along as a secondary column, never the target.
* Drug features default to the ChemBERTa embeddings drevalpy ships, which is
  the available stand-in for the frozen molecular foundation model the design
  calls for. `morgan` recomputes fingerprints with RDKit instead, and `pubchem`
  uses the CACTVS bitstring already in drug_smiles.csv -- both there so the
  representation can be ablated without changing anything else.
* Cell features are gene expression, optionally restricted to a named gene list
  and z-scored per gene. Pathway pooling would need MSigDB, which is not in
  this data drop; --add-omics folds in mutations or copy number for the
  ablation the plan calls for.
* cellosaurus_id is the cell key, not cell_line_name: names collide and get
  re-spelled, accession ids do not. Duplicate rows per cell line are averaged.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

CELL_KEY = "cellosaurus_id"
DRUG_KEY = "pubchem_id"
META_COLS = {"cellosaurus_id", "cell_line_name"}

OMICS_FILES = {
    "expression": "gene_expression.csv",
    "mutations": "mutations.csv",
    "cnv": "copy_number_variation_gistic.csv",
    "methylation": "methylation.csv",
    "proteomics": "proteomics.csv",
}


def read_matrix(path: Path) -> pd.DataFrame:
    """Load one omics CSV keyed by cellosaurus_id, averaging duplicate rows."""
    df = pd.read_csv(path)
    if CELL_KEY not in df.columns:
        raise SystemExit(f"{path}: no {CELL_KEY} column; has {list(df.columns)[:6]}")
    feat = [c for c in df.columns if c not in META_COLS]
    num = df[feat].apply(pd.to_numeric, errors="coerce")   # mutations are True/False
    num.insert(0, CELL_KEY, df[CELL_KEY].astype(str))
    return num.groupby(CELL_KEY, sort=False).mean()


def load_gene_list(root: Path, name: str) -> list[str] | None:
    p = root / "meta" / "gene_lists" / f"{name}.csv"
    if not p.is_file():
        print(f"  [warn] gene list not found: {p}; using all genes")
        return None
    gl = pd.read_csv(p)
    col = "Symbol" if "Symbol" in gl.columns else gl.columns[-1]
    return [str(g) for g in gl[col].dropna().unique()]


def build_drug_features(ds: Path, kind: str, ids: list[str]) -> tuple[np.ndarray, list[str]]:
    """Return (matrix aligned to ids, smiles aligned to ids)."""
    smi_path = ds / "drug_smiles.csv"
    smiles_map: dict[str, str] = {}
    if smi_path.is_file():
        s = pd.read_csv(smi_path)
        s[DRUG_KEY] = s[DRUG_KEY].astype(str)
        if "canonical_smiles" in s.columns:
            smiles_map = dict(zip(s[DRUG_KEY], s["canonical_smiles"].astype(str)))
    smiles = [smiles_map.get(i, "") for i in ids]

    if kind == "chemberta":
        p = ds / "drug_chemberta_embeddings.csv"
        if not p.is_file():
            raise SystemExit(f"{p} not found; try --drug-features morgan")
        e = pd.read_csv(p)
        key = DRUG_KEY if DRUG_KEY in e.columns else e.columns[0]
        e[key] = e[key].astype(str)
        feat = [c for c in e.columns if c not in {key, "drug_name"}]
        e = e.groupby(key, sort=False)[feat].mean()
        X = e.reindex(ids).to_numpy(np.float32)

    elif kind == "pubchem":
        if not smi_path.is_file():
            raise SystemExit("drug_smiles.csv not found")
        s = pd.read_csv(smi_path)
        s[DRUG_KEY] = s[DRUG_KEY].astype(str)
        col = "fingerprint" if "fingerprint" in s.columns else "cactvs_fingerprint"
        fp = dict(zip(s[DRUG_KEY], s[col].astype(str)))
        width = max((len(v) for v in fp.values() if v and v != "nan"), default=0)
        if not width:
            raise SystemExit(f"{col} is empty; try --drug-features morgan")
        rows = []
        for i in ids:
            bits = fp.get(i, "")
            bits = bits if len(bits) == width else "0" * width
            rows.append([1.0 if c == "1" else 0.0 for c in bits])
        X = np.asarray(rows, np.float32)

    elif kind == "morgan":
        try:
            from rdkit import Chem, RDLogger
            from rdkit.Chem import rdFingerprintGenerator
            RDLogger.DisableLog("rdApp.*")
        except ImportError:
            raise SystemExit("RDKit not available; try --drug-features chemberta")
        gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
        rows = []
        for smi in smiles:
            mol = Chem.MolFromSmiles(smi) if smi else None
            if mol is None:
                rows.append(np.zeros(2048, np.float32))
                continue
            rows.append(np.asarray(gen.GetFingerprintAsNumPy(mol), np.float32))
        X = np.vstack(rows)
    else:
        raise SystemExit(f"unknown --drug-features {kind}")

    n_missing = int(np.isnan(X).all(axis=1).sum())
    if n_missing:
        print(f"  [warn] {n_missing} drugs had no {kind} features; filled with 0")
    return np.nan_to_num(X, nan=0.0), smiles


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("dataset")
    ap.add_argument("--data-root", type=Path,
                    default=Path(os.environ.get("DRP_ROOT", str(Path.home() / "drp")))
                    / "data" / "drevalpy")
    ap.add_argument("--out-root", type=Path,
                    default=Path(os.environ.get("DRP_ROOT", str(Path.home() / "drp")))
                    / "data" / "processed")
    # Variants must live side by side: re-running with a different drug
    # representation into the same directory would silently replace the inputs
    # that queued Step C jobs are about to read.
    ap.add_argument("--out-name", default=None,
                    help="output subdirectory under --out-root (default: the dataset name). "
                         "e.g. --out-name GDSC2_morgan, then: 07_multiseed_stepc.sh GDSC2_morgan LDO 10")
    ap.add_argument("--label", default="AUC_curvecurator")
    ap.add_argument("--secondary-label", default="IC50_curvecurator")
    ap.add_argument("--drug-features", default="chemberta",
                    choices=["chemberta", "morgan", "pubchem"])
    # NOT "landmark_genes": the shipped meta archive always contains the toy
    # 13-gene version of that file and drevalpy re-downloads it at the start of
    # every run, so that name can never refer to the real list. 270 genes is the
    # only correct default; every existing processed/ manifest already says
    # landmark_genes_reduced because the flag was passed by hand each time.
    ap.add_argument("--gene-list", default="landmark_genes_reduced",
                    help="name under meta/gene_lists, or the word all")
    ap.add_argument("--add-omics", nargs="*", default=[],
                    choices=["mutations", "cnv", "methylation", "proteomics"],
                    help="extra cell-line views, space separated (for the ablation)")
    ap.add_argument("--keep-featureless-drugs", action="store_true",
                    help="keep drugs whose feature vector is all zeros "
                         "(default: drop them -- see the note in main())")
    ap.add_argument("--no-standardize", action="store_true",
                    help="skip per-feature z-scoring of cell features")
    args = ap.parse_args()

    ds = (args.data_root / args.dataset).expanduser()
    if not ds.is_dir():
        sys.exit(f"dataset not downloaded yet: {ds}\n"
                 f"run a drevalpy job on {args.dataset} first, or check --data-root")

    # ---- responses ----------------------------------------------------
    resp_path = ds / f"{args.dataset}.csv"
    if not resp_path.is_file():
        cands = sorted(p.name for p in ds.glob("*.csv"))
        sys.exit(f"{resp_path} not found. CSVs here: {cands}")
    print(f"reading {resp_path}")
    resp = pd.read_csv(resp_path, low_memory=False)
    for c in (CELL_KEY, DRUG_KEY, args.label):
        if c not in resp.columns:
            sys.exit(f"{resp_path}: missing column {c!r}. "
                     f"available: {[x for x in resp.columns][:25]}")
    resp[CELL_KEY] = resp[CELL_KEY].astype(str)
    resp[DRUG_KEY] = resp[DRUG_KEY].astype(str)

    keep = [CELL_KEY, DRUG_KEY, args.label]
    if args.secondary_label in resp.columns:
        keep.append(args.secondary_label)
    tissue_col = next((c for c in ("tissue", "Tissue", "cancer_type") if c in resp.columns), None)
    if tissue_col:
        keep.append(tissue_col)
    pairs = resp[keep].dropna(subset=[args.label]).copy()
    n_raw = len(pairs)
    # One row per (cell, drug): repeated screens of the same pair are averaged.
    agg = {args.label: "mean"}
    if args.secondary_label in pairs.columns:
        agg[args.secondary_label] = "mean"
    if tissue_col:
        agg[tissue_col] = "first"
    pairs = pairs.groupby([CELL_KEY, DRUG_KEY], as_index=False).agg(agg)
    print(f"  responses: {n_raw:,} rows -> {len(pairs):,} unique (cell, drug) pairs")

    # ---- cell features -------------------------------------------------
    mats = []
    expr = read_matrix(ds / OMICS_FILES["expression"])
    if args.gene_list.lower() != "all":
        genes = load_gene_list(args.data_root, args.gene_list)
        if genes:
            sel = [g for g in genes if g in expr.columns]
            print(f"  gene list {args.gene_list}: {len(sel)}/{len(genes)} present")
            if sel:
                expr = expr[sel]
    expr.columns = [f"expr:{c}" for c in expr.columns]
    mats.append(expr)
    for extra in args.add_omics:
        m = read_matrix(ds / OMICS_FILES[extra])
        m.columns = [f"{extra}:{c}" for c in m.columns]
        mats.append(m)
        print(f"  + {extra}: {m.shape[1]} features")

    cell = mats[0].join(mats[1:], how="inner") if len(mats) > 1 else mats[0]
    cell = cell.dropna(axis=1, how="all")
    cell = cell.fillna(cell.mean(numeric_only=True)).fillna(0.0)
    if not args.no_standardize:
        sd = cell.std(axis=0).replace(0, 1.0)
        cell = (cell - cell.mean(axis=0)) / sd
    print(f"  cell features: {cell.shape[0]} cell lines x {cell.shape[1]} features")

    # ---- restrict to the intersection ----------------------------------
    cell_ids = [c for c in cell.index.astype(str)]
    before = len(pairs)
    pairs = pairs[pairs[CELL_KEY].isin(set(cell_ids))]
    drug_ids = sorted(pairs[DRUG_KEY].unique())
    print(f"  pairs kept after matching cell features: {len(pairs):,} / {before:,}")
    if pairs.empty:
        sys.exit("no pairs left after matching cell features -- check the id columns")

    # ---- drug features --------------------------------------------------
    Xd, smiles = build_drug_features(ds, args.drug_features, drug_ids)
    print(f"  drug features ({args.drug_features}): {Xd.shape[0]} drugs x {Xd.shape[1]}")
    n_smi = sum(1 for s in smiles if s)
    print(f"  SMILES present for {n_smi}/{len(smiles)} drugs "
          f"({'scaffold LDO available' if n_smi == len(smiles) else 'scaffold LDO partial'})")

    # A drug with no SMILES gets an all-zero feature vector from the featurizer,
    # and every such drug gets THE SAME all-zero vector. That is not a missing
    # value, it is a false claim: it tells f_theta that these drugs are
    # identical. Under LDO a held-out zero-vector drug is unpredictable by
    # construction and all of them are predicted alike, which then lands in the
    # score as "the interaction did not generalise". Measured when this was
    # found: CTRPv2 79/545 drugs = 15.6% of pairs, GDSC2 41/287 = 13.2%.
    # Dropping them is the honest option -- no featurizer can rescue a drug with
    # no structure -- and it keeps the naive floor comparable, because
    # 03_train_meanfx.py fits the floor on whatever rows it is handed.
    featureless = [d for d, z in zip(drug_ids, np.abs(Xd).sum(1) == 0) if z]
    n_featureless = len(featureless)
    if featureless and not args.keep_featureless_drugs:
        keep_mask = np.abs(Xd).sum(1) != 0
        before_p = len(pairs)
        pairs = pairs[~pairs[DRUG_KEY].isin(set(featureless))]
        smiles = [sm for sm, k in zip(smiles, keep_mask) if k]
        drug_ids = [d for d, k in zip(drug_ids, keep_mask) if k]
        Xd = Xd[keep_mask]
        n_smi = sum(1 for sm in smiles if sm)
        print(f"  [drop] 특징이 0벡터인 약물 {n_featureless}개 제거 "
              f"-> 약물 {len(drug_ids)}개, 쌍 {len(pairs):,}/{before_p:,}")
        if pairs.empty:
            sys.exit("모든 쌍이 제거됐다 -- --drug-features 를 확인하라")
    elif featureless:
        print(f"  [warn] 특징이 0벡터인 약물 {n_featureless}개를 그대로 둔다 "
              f"(--keep-featureless-drugs). f_theta 에게 서로 구별되지 않는다.")

    # ---- write ----------------------------------------------------------
    out = (args.out_root / (args.out_name or args.dataset)).expanduser()
    out.mkdir(parents=True, exist_ok=True)
    pairs = pairs.rename(columns={CELL_KEY: "cell_id", DRUG_KEY: "drug_id",
                                  args.label: "auc"})
    if args.secondary_label in pairs.columns:
        pairs = pairs.rename(columns={args.secondary_label: "ic50"})
    if tissue_col:
        pairs = pairs.rename(columns={tissue_col: "tissue"})
    pairs.to_parquet(out / "pairs.parquet", index=False)
    np.savez_compressed(out / "cell_feat.npz",
                        X=cell.to_numpy(np.float32),
                        ids=np.array(cell_ids, dtype=object))
    np.savez_compressed(out / "drug_feat.npz",
                        X=Xd.astype(np.float32),
                        ids=np.array(drug_ids, dtype=object),
                        smiles=np.array(smiles, dtype=object))

    manifest = {
        "dataset": args.dataset, "out_name": args.out_name or args.dataset,
        "label": args.label,
        "drug_features": args.drug_features, "gene_list": args.gene_list,
        "add_omics": args.add_omics, "standardized": not args.no_standardize,
        "n_pairs": int(len(pairs)), "n_cells": int(cell.shape[0]),
        "n_drugs": int(len(drug_ids)),
        "cell_dim": int(cell.shape[1]), "drug_dim": int(Xd.shape[1]),
        "smiles_coverage": f"{n_smi}/{len(smiles)}",
        "featureless_drugs": n_featureless,
        "featureless_dropped": bool(featureless) and not args.keep_featureless_drugs,
    }
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2))

    print(f"\nwrote {out}/")
    print(json.dumps(manifest, indent=2))
    print(f"\n다음 단계:\n"
          f"  python $DRP_ROOT/scripts/03_train_meanfx.py \\\n"
          f"    --pairs {out}/pairs.parquet \\\n"
          f"    --cell-feat {out}/cell_feat.npz \\\n"
          f"    --drug-feat {out}/drug_feat.npz \\\n"
          f"    --test-mode LDO --scaffold-ldo --seed 0")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
