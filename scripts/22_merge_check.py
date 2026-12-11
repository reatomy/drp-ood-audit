#!/usr/bin/env python
"""
병합 가설 — ens_sd 가 인식적 불확실성인가, 약물의 출처 연구인가.

    22_merge_check.py --stepc-dir results/stepc_GDSC2_PRISM_LDO \
        --train-data data/processed/GDSC2_PRISM --mode LDO \
        --source-ref data/processed/GDSC2_nz

WHY. 조건부 f_theta 가 GDSC2_PRISM LDO 에서 무조건 버전을 유의하게 이겼다
(RMSE −0.0021, p=0.001, 27/30). 그런데 GDSC2_nz LDO 에서 사라지고(p=0.119)
GDSC2_PRISM LPO 에서 뒤집혔다(+0.0111, p=0.000). GDSC2_PRISM 은 두 연구를
합쳐 데이터셋별로 z-score 한 병합 데이터셋이므로, ens_sd 가 인식적 불확실성이
아니라 **약물이 어느 연구에서 왔는지**를 감지했을 가능성이 있다.

THE MECHANICAL ROUTE, which is why this is the first suspect. PRISM is a pooled
screen: fewer, noisier observations per drug. 13_merge_prism z-scored the label
PER DATASET. MeanEffects.fit uses count-based shrinkage (lambda=5), so a drug
with fewer observations gets b_d pulled harder toward 0 and leaves a larger
residual for f_theta. ens_sd is the spread of MODEL predictions across seeds, so
a drug whose b_d is poorly determined has f_theta compensating differently each
seed -- ens_sd rises MECHANICALLY, with no epistemic content at all. And the
same slack gives f_theta more to grab, which looks like "advantage".

TWO TESTS, the second decisive.

 1. Association. Is ens_sd higher for PRISM-origin drugs, and is the top ens_sd
    quintile predominantly PRISM?
 2. WITHIN-SOURCE GATE. Re-run the gate separately inside each source. If the
    advantage vanishes within GDSC2-origin drugs AND within PRISM-origin drugs,
    but appears when the two are pooled, the effect is purely between-source --
    a Simpson-type artefact of the merge, not a property of the model.

PREDICTION, written before running (the habit that has already caught one wrong
call in this project): test 1 shows ens_sd higher for PRISM, test 2 shows the
within-source advantage at or near zero on both sides. If instead the advantage
survives within sources, the merge hypothesis is wrong and the non-replication
needs another explanation.

HOW SOURCE IS DETERMINED. A `source` column in pairs.parquet if 13_merge_prism
left one; otherwise membership of the drug id in --source-ref (a GDSC2-only
processed input). The script says which rule it used and how many drugs fall in
both, because a drug screened by both studies is not cleanly attributable.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import os
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats


def load_sibling(name: str, stem: str):
    path = Path(__file__).resolve().parent / name
    spec = importlib.util.spec_from_file_location(stem, path)
    if spec is None or spec.loader is None:
        sys.exit(f"cannot import {path}")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[stem] = mod
    spec.loader.exec_module(mod)
    return mod


def under_root(q, root: Path):
    if q is None:
        return None
    q = Path(q).expanduser()
    return q if q.is_absolute() else (root / q)


def rmse(y, p):
    return float(np.sqrt(np.mean((np.asarray(p, float) - np.asarray(y, float)) ** 2)))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--stepc-dir", required=True)
    ap.add_argument("--train-data", required=True)
    ap.add_argument("--mode", default="LDO", choices=["LPO", "LCO", "LDO"])
    ap.add_argument("--source-ref", default="data/processed/GDSC2_nz",
                    help="GDSC2 단독 입력 — 여기 있는 약물을 GDSC2 출처로 본다")
    ap.add_argument("--min-other-seeds", type=int, default=3)
    ap.add_argument("--cal-frac", type=float, default=0.5)
    ap.add_argument("--quantiles", type=float, nargs="+", default=[0.5, 0.6, 0.7, 0.8, 0.9])
    ap.add_argument("--publish", action="store_true")
    args = ap.parse_args()

    root = Path(os.environ.get("DRP_ROOT", str(Path.home() / "drp")))
    args.stepc_dir = under_root(args.stepc_dir, root)
    args.train_data = under_root(args.train_data, root)
    args.source_ref = under_root(args.source_ref, root)

    m03 = load_sibling("03_train_meanfx.py", "meanfx")
    m18 = load_sibling("18_conformal.py", "conf")

    man = json.loads((args.train_data / "manifest.json").read_text())
    out_name = man.get("out_name") or man["dataset"]
    ds = m03.load_real(args.train_data / "pairs.parquet",
                       args.train_data / "cell_feat.npz",
                       args.train_data / "drug_feat.npz", "auc")
    dz = np.load(args.train_data / "drug_feat.npz", allow_pickle=True)
    drug_ids = [str(x) for x in dz["ids"]]

    # ---- 출처 판정 --------------------------------------------------------
    pairs = pd.read_parquet(args.train_data / "pairs.parquet")
    src_col = next((c for c in ("source", "dataset", "study") if c in pairs.columns), None)
    if src_col:
        m = (pairs.groupby("drug_id")[src_col]
             .agg(lambda v: v.mode().iat[0]).astype(str).to_dict())
        is_gdsc = np.array([str(m.get(d, "")).upper().startswith("GDSC")
                            for d in drug_ids])
        rule = f"pairs.parquet 의 '{src_col}' 컬럼"
        both = 0
    else:
        ref = np.load(args.source_ref / "drug_feat.npz", allow_pickle=True)
        ref_ids = {str(x) for x in ref["ids"]}
        is_gdsc = np.array([d in ref_ids for d in drug_ids])
        rule = f"{args.source_ref.name} 의 약물 id 포함 여부"
        both = 0  # 포함 여부로는 양쪽 소속을 구별할 수 없다 — 아래에 명시
    print(f"입력     : {out_name} · 약물 {len(drug_ids)} · 라벨 sd {ds.y.std():.4f}")
    print(f"출처 규칙: {rule}")
    print(f"           GDSC2 출처 {int(is_gdsc.sum())} · PRISM 출처 {int((~is_gdsc).sum())}")
    if not src_col:
        print("           [주의] 포함 여부로 판정했으므로 두 연구가 모두 스크리닝한")
        print("           약물은 GDSC2 쪽으로 분류된다. source 컬럼이 있으면 그쪽이 정확하다.")

    files = sorted(args.stepc_dir.glob(f"preds_{args.mode}_seed*.npz"),
                   key=lambda p: int(p.stem.split("seed")[-1]))
    if not files:
        sys.exit(f"preds 없음: {args.stepc_dir}")
    cfg_p = args.stepc_dir / f"meanfx_{args.mode}_seed0.json"
    cfg = json.loads(cfg_p.read_text())["config"] if cfg_p.is_file() else {}
    scaffold = bool(cfg.get("scaffold_ldo", False))
    split_key = ds.drug
    if args.mode == "LDO" and scaffold and ds.smiles is not None:
        split_key = m03.scaffold_groups(ds.smiles)[ds.drug]
    print(f"seed     : {len(files)}개 · scaffold={scaffold}")

    bag = defaultdict(list)
    recs = []
    for f in files:
        z = np.load(f, allow_pickle=True)
        r = {k: z[k] for k in ("y", "naive", "model", "cell", "drug")}
        r["seed"] = int(f.stem.split("seed")[-1])
        recs.append(r)
        for c, d, m_ in zip(r["cell"], r["drug"], r["model"]):
            bag[(int(c), int(d))].append(float(m_))

    # ---- 검정 1: 연관 -----------------------------------------------------
    sd_all, src_all, adv_all = [], [], []
    for r in recs:
        raw = m18.ensemble_sd(bag, r["cell"], r["drug"], r["model"], args.min_other_seeds)
        ok = np.isfinite(raw)
        sd_all.append(raw[ok])
        src_all.append(is_gdsc[r["drug"][ok]])
        adv_all.append((np.abs(r["y"] - r["naive"]) - np.abs(r["y"] - r["model"]))[ok])
    sd = np.concatenate(sd_all); src = np.concatenate(src_all); adv = np.concatenate(adv_all)

    lines = []
    def emit(s=""):
        lines.append(s); print(s)

    emit()
    emit("=" * 78)
    emit(f"병합 가설 검정 — {out_name} / {args.mode}")
    emit("=" * 78)
    emit()
    emit("--- 검정 1: ens_sd 가 출처와 연관되는가 ---")
    g, p_ = sd[src], sd[~src]
    emit(f"  GDSC2 출처  ens_sd 중앙값 {np.median(g):.4f} (n={len(g):,})")
    emit(f"  PRISM 출처  ens_sd 중앙값 {np.median(p_):.4f} (n={len(p_):,})")
    if len(g) > 10 and len(p_) > 10:
        u = stats.mannwhitneyu(p_, g, alternative="two-sided")
        emit(f"  Mann-Whitney p={u.pvalue:.3g} · PRISM 이 더 큰가: "
             f"{'예' if np.median(p_) > np.median(g) else '아니오'}")
    edges = np.quantile(sd, np.linspace(0, 1, 6)); edges[0], edges[-1] = -np.inf, np.inf
    b = np.digitize(sd, edges[1:-1])
    emit(f"  {'분위':>4s} {'PRISM 비율':>10s} {'advantage 평균':>14s} {'n':>10s}")
    for k in range(5):
        msk = b == k
        if msk.sum() < 20:
            continue
        emit(f"  {k:4d} {1 - src[msk].mean():10.3f} {adv[msk].mean():+14.4f} {int(msk.sum()):10,}")
    emit("  상위 분위가 PRISM 에 몰리고 advantage 도 거기 몰리면, 게이트는")
    emit("  불확실성이 아니라 출처를 켠 것이다.")

    # ---- 검정 2: 출처 안에서 게이트 ---------------------------------------
    emit()
    emit("--- 검정 2 (결정적): 출처 안에서 게이트를 돌리면 ---")
    emit(f"  {'범위':>12s} {'floor':>9s} {'무조건':>9s} {'조건부':>9s} {'게이트−무조건':>13s} {'우세':>7s}")
    summary = {}
    for label, pick in (("전체(합침)", None), ("GDSC2 출처만", True), ("PRISM 출처만", False)):
        rows = []
        for r in recs:
            y = r["y"].astype(float); fl = r["naive"].astype(float); mo = r["model"].astype(float)
            ft = mo - fl
            raw = m18.ensemble_sd(bag, r["cell"], r["drug"], mo, args.min_other_seeds)
            usable = np.isfinite(raw)
            if pick is not None:
                usable &= (is_gdsc[r["drug"]] == pick)
            if usable.sum() < 500:
                continue
            _tr, _va, te = m03.make_split(ds.cell, split_key, args.mode, r["seed"])
            keys = (split_key[te] if args.mode == "LDO"
                    else r["cell"] if args.mode == "LCO" else np.arange(len(y)))
            cal, ev = m18.group_split(keys, args.cal_frac,
                                      np.random.default_rng(2000 + r["seed"]))
            cal &= usable; ev &= usable
            if cal.sum() < 200 or ev.sum() < 200:
                continue
            best = None
            for q in args.quantiles:
                t = float(np.quantile(raw[cal], q))
                gg = (raw > t).astype(float)
                e = rmse(y[cal], fl[cal] + gg[cal] * ft[cal])
                if best is None or e < best[1]:
                    best = (t, e)
            gg = (raw > best[0]).astype(float)
            rows.append((rmse(y[ev], fl[ev]), rmse(y[ev], mo[ev]),
                         rmse(y[ev], (fl + gg * ft)[ev])))
        if not rows:
            emit(f"  {label:>12s} (seed 가 모자라 계산 불가)")
            continue
        a = np.array(rows)
        d = a[:, 2].mean() - a[:, 1].mean()
        wins = int((a[:, 2] < a[:, 1]).sum())
        emit(f"  {label:>12s} {a[:,0].mean():9.4f} {a[:,1].mean():9.4f} "
             f"{a[:,2].mean():9.4f} {d:+13.4f} {wins:4d}/{len(a)}")
        summary[label] = {"floor": a[:, 0].mean(), "ungated": a[:, 1].mean(),
                          "gated": a[:, 2].mean(), "delta": d,
                          "wins": wins, "n_seed": len(a)}
    emit()
    emit("  판정 기준: 출처 안에서 게이트−무조건 이 0 에 붙고 합쳤을 때만 음수면,")
    emit("  효과는 출처 간 차이이고 병합의 산물이다 (Simpson 형). 출처 안에서도")
    emit("  음수가 유지되면 병합 가설은 틀렸고 비재현의 이유는 다른 데 있다.")
    emit()
    emit("  seed 평균이다. 주장하려면 08_paired_bootstrap.py 를 거쳐야 한다.")

    if args.publish:
        ctl = Path(os.environ.get("DRP_CONTROL", str(root / "control")))
        if (ctl / ".git").is_dir():
            (ctl / "results").mkdir(parents=True, exist_ok=True)
            md = ctl / "results" / f"mergecheck_{out_name}_{args.mode}.md"
            md.write_text(
                f"# 병합 가설 검정 — {out_name} / {args.mode}\n\n"
                "_22_merge_check.py_\n\n"
                "ens_sd 가 인식적 불확실성인가, 약물의 출처 연구인가.\n\n"
                "```\n" + "\n".join(lines) + "\n```\n", encoding="utf-8")
            print(f"\npublished: {md}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
