#!/usr/bin/env python
"""
Aggregate a drevalpy run into the baseline table Step C has to beat.

drevalpy writes one predictions CSV per model, split mode and CV fold, but the
`report` subcommand did not produce an aggregate here. This recomputes the
metrics directly, using the SAME definitions as 03_train_meanfx.py's evaluate()
-- per-drug and per-cell-line correlations averaged over groups, never the
pooled correlation, which is inflated by between-drug variance (Simpson's
paradox). Matching definitions is the point: a baseline measured differently
from the model is not a baseline.

Metrics are computed per CV fold and then averaged across folds, so the spread
across folds is visible and small gaps can be recognised as noise.

    python 04_summarize_baselines.py <run_dir> [--min-n 5]

<run_dir> is the directory holding LPO/ LCO/ LDO/, e.g.
    ~/drp/results/base_20261111_1343/base_20261111_1343/TOYv1
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

CELL = "cell_line_name"
DRUG = "pubchem_id"
Y = "response"
YHAT = "predictions"


def grouped_corr(df: pd.DataFrame, key: str, min_n: int) -> tuple[float, float, int]:
    """Mean per-group Pearson and Spearman over groups with >= min_n points."""
    pear, spear = [], []
    for _, g in df.groupby(key, sort=False):
        if len(g) < min_n:
            continue
        y, p = g[Y].to_numpy(float), g[YHAT].to_numpy(float)
        # np.unique, not std: a float32 std can underflow to 0 for data that
        # does vary. "At least two distinct values" is exactly the condition
        # that makes a correlation defined, and it silences scipy's
        # ConstantInputWarning at the source instead of muting the category.
        if np.unique(y).size < 2 or np.unique(p).size < 2:
            continue
        pear.append(float(np.corrcoef(y, p)[0, 1]))
        spear.append(float(stats.spearmanr(y, p).statistic))
    if not pear:
        return float("nan"), float("nan"), 0
    return float(np.mean(pear)), float(np.mean(spear)), len(pear)


def fold_metrics(df: pd.DataFrame, min_n: int) -> dict[str, float]:
    resid = df[YHAT].to_numpy(float) - df[Y].to_numpy(float)
    pd_p, pd_s, n_d = grouped_corr(df, DRUG, min_n)
    pc_p, pc_s, n_c = grouped_corr(df, CELL, min_n)
    # Two different counts, and conflating them is misleading. n_drugs/n_cells
    # are the groups this MODEL could be scored on -- a naive predictor that is
    # constant within a cell line contributes zero cell groups. n_*_groups are
    # the groups the SPLIT actually contains, which is a property of the data
    # and the same for every model. Report the latter when describing the split.
    return {
        "rmse": float(np.sqrt(np.mean(resid**2))),
        "mae": float(np.mean(np.abs(resid))),
        "drug_r": pd_p, "drug_rho": pd_s, "n_drugs": n_d,
        "cell_r": pc_p, "cell_rho": pc_s, "n_cells": n_c,
        "n_drug_groups": int((df.groupby(DRUG).size() >= min_n).sum()),
        "n_cell_groups": int((df.groupby(CELL).size() >= min_n).sum()),
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    # Several run dirs, because each queued job is its own drevalpy run and so
    # produces its own base_<timestamp>/ tree holding a single split mode.
    ap.add_argument("run_dirs", type=Path, nargs="+")
    ap.add_argument("--min-n", type=int, default=5)
    ap.add_argument("--csv", type=Path, help="also write the table here")
    args = ap.parse_args()

    mode_dirs: list[Path] = []
    for rd in args.run_dirs:
        root = rd.expanduser()
        if not root.is_dir():
            sys.exit(f"not a directory: {root}")
        found = [p for p in sorted(root.iterdir())
                 if p.is_dir() and p.name in {"LPO", "LCO", "LDO"}]
        if not found:
            print(f"  [warn] no LPO/LCO/LDO under {root}", file=sys.stderr)
        mode_dirs.extend(found)

    rows = []
    for mode_dir in mode_dirs:
        mode = mode_dir.name
        for model_dir in sorted(p for p in mode_dir.iterdir() if p.is_dir()):
            if model_dir.name == "splits":
                continue
            files = sorted((model_dir / "predictions").glob("predictions_split_*.csv"))
            if not files:
                continue
            per_fold = []
            for f in files:
                df = pd.read_csv(f)
                missing = {CELL, DRUG, Y, YHAT} - set(df.columns)
                if missing:
                    print(f"  [skip] {f}: missing {sorted(missing)}", file=sys.stderr)
                    continue
                per_fold.append(fold_metrics(df.dropna(subset=[Y, YHAT]), args.min_n))
            if not per_fold:
                continue
            agg = {"split": mode, "model": model_dir.name, "folds": len(per_fold)}
            for k in ("rmse", "mae", "drug_r", "drug_rho", "cell_r", "cell_rho"):
                vals = np.array([d[k] for d in per_fold], float)
                good = vals[np.isfinite(vals)]
                # A metric can be nan in every fold -- e.g. per-drug correlation
                # for NaiveDrugMean, whose prediction is constant within a drug.
                # Calling nanmean on an all-nan slice warns; just report nan.
                agg[k] = float(good.mean()) if good.size else float("nan")
                agg[k + "_sd"] = float(good.std()) if good.size else float("nan")
            agg["n_drugs"] = int(np.mean([d["n_drugs"] for d in per_fold]))
            agg["n_cells"] = int(np.mean([d["n_cells"] for d in per_fold]))
            agg["n_drug_groups"] = int(np.mean([d["n_drug_groups"] for d in per_fold]))
            agg["n_cell_groups"] = int(np.mean([d["n_cell_groups"] for d in per_fold]))
            rows.append(agg)

    if not rows:
        sys.exit(f"no predictions found under {root}")
    tab = pd.DataFrame(rows)
    # Collected across modes and reported at the end, so an incomplete run
    # cannot be missed by someone who only reads the last screen.
    problems: list[str] = []
    incomplete: list[str] = []

    for mode in ("LPO", "LCO", "LDO"):
        sub = tab[tab.split == mode]
        if sub.empty:
            continue
        sub = sub.sort_values("rmse")
        floor = sub[sub.model == "NaiveMeanEffectsPredictor"]
        fl_rmse = float(floor.rmse.iloc[0]) if len(floor) else float("nan")
        fl_dr = float(floor.drug_r.iloc[0]) if len(floor) else float("nan")

        # A timed-out run leaves some models with fewer folds than others, and a
        # run killed early can leave the floor missing entirely. Both produce a
        # table that looks ordinary, so say it outright.
        expected = int(sub.folds.max())
        short = sub[sub.folds < expected]

        print(f"\n{'=' * 92}")
        print(f"{mode}   (낮은 RMSE 순 · 최대 {expected}-fold 평균 ± 표준편차)")
        print("=" * 92)
        print(f"{'model':30s} {'RMSE':>15s} {'drug_r':>15s} {'cell_r':>15s}  vs floor")
        print("-" * 92)
        for _, r in sub.iterrows():
            mark = ""
            if r.model != "NaiveMeanEffectsPredictor" and np.isfinite(fl_rmse):
                better = r.rmse < fl_rmse
                mark = f"{'↓' if better else '↑'}{abs(r.rmse - fl_rmse):.4f}"
                if not better:
                    mark += "  (floor 못 넘음)"
            flag = "  <<< FLOOR" if r.model == "NaiveMeanEffectsPredictor" else ""
            if r.folds < expected:
                flag += f"  [불완전 {int(r.folds)}/{expected} fold]"
            print(f"{r.model:30s} "
                  f"{r.rmse:7.4f}±{r.rmse_sd:<6.4f} "
                  f"{r.drug_r:7.4f}±{r.drug_rho_sd:<6.4f} "
                  f"{r.cell_r:7.4f}±{r.cell_r_sd:<6.4f}  {mark}{flag}")

        incomplete.extend(
            f"{mode}/{r.model} {int(r.folds)}/{expected} fold" for _, r in short.iterrows())

        if not len(floor):
            problems.append(
                f"{mode}: NaiveMeanEffectsPredictor 가 없다 — floor 없이 트리 수치만 남았다. "
                f"실행이 끝까지 가지 못했다는 뜻이고, 'floor 대비' 비교를 할 수 없다.")
            print("\n  ⚠ floor(NaiveMeanEffects) 결과가 없다 — 비교 불가")
        elif not np.isfinite(fl_rmse):
            problems.append(f"{mode}: floor RMSE 가 nan 이다 — 비교 불가")
            print("\n  ⚠ floor RMSE 가 nan — 비교 불가")
        else:
            print(f"\n  floor(NaiveMeanEffects): RMSE {fl_rmse:.4f} · drug_r {fl_dr:.4f}")
        if len(short):
            print(f"  ⚠ 불완전한 모델 {len(short)}개 — fold 수가 서로 달라 비교가 공정하지 않다")
        # Split-level counts: identical for every model, so take the max over
        # rows rather than whichever model sorted first.
        print(f"  split 그룹 수: 약물 {int(sub.n_drug_groups.max())}개 · "
              f"세포주 {int(sub.n_cell_groups.max())}개 "
              f"(fold당 {args.min_n}행 이상인 그룹)")
        print(f"  점수화된 그룹 수는 모델마다 다르다 — 그룹 안에서 예측이 상수인 "
              f"모델은 그 그룹에서 상관계수가 정의되지 않아 제외된다.")

    if args.csv:
        args.csv.parent.mkdir(parents=True, exist_ok=True)
        tab.to_csv(args.csv, index=False)
        print(f"\nwrote {args.csv}")

    if incomplete or problems:
        print(f"\n{'=' * 92}\n완결성 경고\n{'=' * 92}")
        for m in problems:
            print(f"  [FAIL] {m}")
        for m in incomplete:
            print(f"  [불완전] {m}")
        print("\n  이 표의 'floor 대비' 비교는 신뢰할 수 없다. "
              "타임아웃이나 중단으로 일부 모델이 끝까지 가지 못했다.")
        return 2 if problems else 0
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
