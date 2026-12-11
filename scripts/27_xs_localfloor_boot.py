#!/usr/bin/env python
"""
Paired bootstrap CI for "a model trained on another study vs a floor fitted on
the target study" -- the local-floor comparison that 16 reports as a point
estimate only (paper Table 8).

    python 27_xs_localfloor_boot.py <run_dir> --test <STUDY> [--n-boot 2000]
                                    [--lf-seeds 5] [--json out.json]
    python 27_xs_localfloor_boot.py --self-test

<run_dir> is a 15_crossstudy.sh output (e.g. results/xs_20261128_0325). The
tree and the row rules are 16's, and so is the code: reading, row matching,
the local floor and the scale rule are imported from 16, not copied -- a copy
drifts, and drift is what this repository keeps paying for.

WHAT IS COMPARED. For every model in the run, on the target study:
  RMSE(model) - RMSE(local floor), on identical rows, averaged over the
  training folds exactly as 16 averages them; and the relative gap
  (model - floor) / floor, which is the "+29.3% .. +59.6%" of Table 8.

THE ROWS ARE NOT THE SAME IN EVERY FOLD, and that is correct. In LPO
cross-study evaluation the pairs a fold trained on are removed from its
scoring set (the overlap rule), so each fold scores a slightly different
subset of the target study (CTRPv2 -> CCLE: 4,663 .. 5,041 rows). Taking the
intersection over folds would change the population -- the first draft of
this script did exactly that and got 3,777 rows where Table 8 has 4,754.
So each fold keeps its own rows (16's per-fold rule xs-model-rows: the rows
every model scored in that fold), and the bootstrap resamples the UNION of
rows once per draw: every fold sees the same draw, restricted to its rows.
At unit weights this reproduces 16's numbers.

THE LOCAL FLOOR is fitted out-of-fold on each fold's own rows, as in 16.
16 fits it on each model's file in that file's row order, so its value moves
in the fourth decimal between models; here rows are put in canonical
(cell, drug, label) order first, so it is one number per fold. The
out-of-fold assignment is still random, so the floor is refitted with
--lf-seeds seeds and the spread is reported.

TWO RESAMPLING UNITS, both reported.
  rows   -- the unit 08 uses for RMSE: every (cell, drug) row independent.
  drugs  -- cluster bootstrap over drugs. A study change shifts a whole drug,
            so rows of one drug are not independent; this is the
            conservative interval, wide when drugs are few (CCLE has 24).
Plus the across-fold view: per-fold margins, folds favouring the model, and
a one-sample t-test -- the analogue of 08's across-seed verdict.
"""
from __future__ import annotations

import argparse
import importlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
m16 = importlib.import_module("16_crossstudy_report")

CELL, DRUG, Y, YHAT = m16.CELL, m16.DRUG, m16.Y, m16.YHAT
FLOOR_MODEL = "NaiveMeanEffectsPredictor"
REP = "_rep"


# ---------------------------------------------------------------- core math
# sq: (folds, U) squared residuals, 0 where the row is not in that fold.
# mask: (folds, U) 1.0 where the row is in that fold.
def fold_rmse(sq: np.ndarray, mask: np.ndarray, w: np.ndarray | None = None) -> np.ndarray:
    if w is None:
        return np.sqrt(sq.sum(axis=1) / mask.sum(axis=1))
    return np.sqrt((sq @ w) / (mask @ w))


def group_sums(a: np.ndarray, groups: np.ndarray, k: int) -> np.ndarray:
    """(folds, U) -> (folds, k) sums within each group."""
    return np.stack([np.bincount(groups, weights=row, minlength=k) for row in a])


def boot_margin(sq_m, sq_f, mask, groups, n_boot, rng):
    """Bootstrap of the fold-averaged RMSE margin and relative gap.

    groups=None -> rows are the units; else whole groups are. Model and floor
    get the SAME draw, and every fold gets the same draw (paired twice)."""
    if groups is None:
        um, uf, uc = sq_m, sq_f, mask
    else:
        k = int(groups.max()) + 1
        um, uf, uc = (group_sums(a, groups, k) for a in (sq_m, sq_f, mask))
    k = um.shape[1]
    p = np.full(k, 1.0 / k)
    d = np.empty(n_boot)
    rel = np.empty(n_boot)
    for i in range(n_boot):
        w = rng.multinomial(k, p).astype(float)
        den = uc @ w
        ok = den > 0  # a fold whose rows all fell out of this draw is skipped
        rm = np.sqrt((um @ w)[ok] / den[ok]).mean()
        rf = np.sqrt((uf @ w)[ok] / den[ok]).mean()
        d[i] = rm - rf
        rel[i] = (rm - rf) / rf
    return d, rel


def ci(x: np.ndarray) -> tuple[float, float]:
    lo, hi = np.percentile(x, [2.5, 97.5])
    return float(lo), float(hi)


# ---------------------------------------------------------------- loading
def load_direction(run_dir: Path, test: str):
    """Union of the per-fold scored rows, in canonical order.

    Returns train, mode, models, y (U,), cells (U,), drugs (U,),
    mask (folds, U), preds {model: (folds, U), nan where absent}, info."""
    mode_dirs = m16.find_mode_dirs(run_dir)
    if len(mode_dirs) != 1:
        raise SystemExit(f"{run_dir}: mode 디렉터리가 {len(mode_dirs)}개 -- 하나여야 한다")
    mode_dir = mode_dirs[0]
    train, mode = mode_dir.parent.name, mode_dir.name

    files: dict[str, dict[str, Path]] = {}
    for md in sorted(p for p in mode_dir.iterdir() if p.is_dir()):
        xd = md / "cross_study"
        for f in sorted(xd.glob(f"cross_study_{test}_split_*.csv")) if xd.is_dir() else []:
            if m := m16.XS_RE.match(f.name):
                files.setdefault(md.name, {})[m["split"]] = f
    if not files:
        raise SystemExit(f"{run_dir}: {test} 로의 cross_study 파일이 없다")
    splits = sorted({s for v in files.values() for s in v}, key=int)
    for model, v in files.items():
        if set(v) != set(splits):
            raise SystemExit(f"{model}: fold {sorted(v)} != {splits}")
    models = sorted(files)

    # Per fold: the rows every model scored (16's rule xs-model-rows).
    # A (cell, drug) pair can occur twice -- CCLE ships replicates (10 pairs x
    # 2 rows on this drop, different labels). 16 keeps every row of a common
    # pair, so this does too; replicates are told apart by rank in label
    # order, which is the same in every file because the labels are.
    per_fold: dict[str, dict[str, pd.DataFrame]] = {}
    for s in splits:
        frames = {}
        for model in models:
            d = m16.read(files[model][s])
            if d is None:
                raise SystemExit(f"{files[model][s]}: 읽을 수 없다")
            frames[model] = d
        common = set.intersection(*(m16.pair_set(d) for d in frames.values()))
        keyed = {}
        for model, d in frames.items():
            d = m16.restrict(d, common).sort_values([CELL, DRUG, Y], kind="stable").copy()
            d[REP] = d.groupby([CELL, DRUG]).cumcount()
            keyed[model] = d.set_index([CELL, DRUG, REP])
        ref = keyed[models[0]].index.sort_values()
        for model, d in keyed.items():
            if not d.index.sort_values().equals(ref):
                raise SystemExit(f"{model} split {s}: 공통 행이 다른 모델과 다르다")
        per_fold[s] = keyed

    union = per_fold[splits[0]][models[0]].index
    for s in splits[1:]:
        union = union.union(per_fold[s][models[0]].index)
    union = union.sort_values()
    U, F = len(union), len(splits)
    y = np.full(U, np.nan)
    mask = np.zeros((F, U))
    preds = {m: np.full((F, U), np.nan) for m in models}
    for j, s in enumerate(splits):
        pos = union.get_indexer(per_fold[s][models[0]].index)
        mask[j, pos] = 1.0
        for model in models:
            d = per_fold[s][model].loc[union[pos]]
            yy = d[Y].to_numpy(float)
            seen = ~np.isnan(y[pos])
            if not np.array_equal(y[pos][seen], yy[seen]):
                raise SystemExit(f"{model} split {s}: 같은 행의 라벨이 fold/모델마다 다르다")
            y[pos] = yy
            preds[model][j, pos] = d[YHAT].to_numpy(float)
    cells = union.get_level_values(0).to_numpy()
    drugs = union.get_level_values(1).to_numpy()
    info = {"folds": F, "union_rows": U,
            "rows_per_fold": [int(r) for r in mask.sum(axis=1)]}
    return train, mode, models, y, cells, drugs, mask, preds, info


def local_floor(y, cells, drugs, mask, seed):
    """(folds, U) local-floor predictions, fitted out-of-fold within each
    fold's own rows (as 16 does), nan outside them."""
    out = np.full(mask.shape, np.nan)
    for j in range(mask.shape[0]):
        pos = np.flatnonzero(mask[j])
        df = pd.DataFrame({CELL: cells[pos], DRUG: drugs[pos], Y: y[pos]})
        out[j, pos] = m16.local_floor_preds(df, seed=seed)
    return out


def sqres(p, y, mask):
    return np.where(mask > 0, (p - y) ** 2, 0.0)


# ---------------------------------------------------------------- report
def run(run_dir: Path, test: str, n_boot: int, lf_seeds: int) -> dict:
    train, mode, models, y, cells, drugs, mask, preds, info = load_direction(run_dir, test)
    drug_codes, _ = pd.factorize(drugs, sort=True)

    lf = local_floor(y, cells, drugs, mask, seed=m16.LOCAL_FLOOR_SEED)
    sq_f = sqres(lf, y, mask)
    lf_rmse = float(fold_rmse(sq_f, mask).mean())
    lf_seed_rmse = [lf_rmse] + [
        float(fold_rmse(sqres(local_floor(y, cells, drugs, mask, s), y, mask), mask).mean())
        for s in range(1, lf_seeds)]

    # Best model by 16's rule: lowest transferred RMSE, excluding the floor,
    # and excluding feature-using models across an expression-scale mismatch.
    rm = {m: float(fold_rmse(sqres(preds[m], y, mask), mask).mean()) for m in models}
    cand = [m for m in models if m != FLOOR_MODEL
            and not (m16.scale_mismatch(train, test) and m16.uses_features(m))]
    best = min(cand, key=rm.get) if cand else None

    out = {"run_dir": str(run_dir), "train": train, "test": test, "mode": mode,
           **info, "mean_rows_per_fold": float(np.mean(info["rows_per_fold"])),
           "n_drugs": int(drug_codes.max()) + 1, "n_cells": int(pd.Series(cells).nunique()),
           "n_boot": n_boot, "local_floor_rmse": lf_rmse,
           "local_floor_rmse_oof_seeds": lf_seed_rmse,
           "transferred_floor_rmse": rm.get(FLOOR_MODEL),
           "best_model": best, "scale_mismatch": m16.scale_mismatch(train, test),
           "models": {}}
    for m in models:
        sq_m = sqres(preds[m], y, mask)
        per_fold = fold_rmse(sq_m, mask) - fold_rmse(sq_f, mask)
        rng = np.random.default_rng(0)  # same draws for every model
        d_rows, r_rows = boot_margin(sq_m, sq_f, mask, None, n_boot, rng)
        d_drug, r_drug = boot_margin(sq_m, sq_f, mask, drug_codes, n_boot, rng)
        t = stats.ttest_1samp(per_fold, 0.0) if len(per_fold) > 1 else None
        out["models"][m] = {
            "rmse": rm[m], "delta": rm[m] - lf_rmse, "rel": (rm[m] - lf_rmse) / lf_rmse,
            "ci_rows_delta": ci(d_rows), "ci_rows_rel": ci(r_rows),
            "ci_drugs_delta": ci(d_drug), "ci_drugs_rel": ci(r_drug),
            "per_fold_delta": per_fold.tolist(),
            "folds_model_better": int((per_fold < 0).sum()),
            "fold_sd": float(per_fold.std()),
            "t_p": float(t.pvalue) if t is not None else float("nan"),
        }
    return out


def emit(o: dict) -> None:
    print(f"\n===== {o['train']} {o['mode']} -> {o['test']}  ({o['run_dir']}) =====")
    print(f"rows/fold {min(o['rows_per_fold']):,}–{max(o['rows_per_fold']):,} "
          f"(mean {o['mean_rows_per_fold']:,.0f}; union {o['union_rows']:,}) · 약물 {o['n_drugs']} · "
          f"세포주 {o['n_cells']} · fold {o['folds']} · bootstrap {o['n_boot']}")
    s = o["local_floor_rmse_oof_seeds"]
    print(f"local floor {o['local_floor_rmse']:.4f}  (OOF seed {len(s)}개: "
          f"{min(s):.4f}–{max(s):.4f}, sd {np.std(s):.5f})"
          + (f" · transferred floor {o['transferred_floor_rmse']:.4f}"
             if o["transferred_floor_rmse"] is not None else ""))
    if o["scale_mismatch"]:
        print("  발현 스케일 불일치 -- 피처 사용 모델은 최고 모델 후보에서 제외 (16 과 같은 규칙)")
    print(f"  {'model':30s} {'RMSE':>7s} {'Δ':>8s} {'rel':>7s}  "
          f"{'rows 95% CI (rel)':>19s}  {'drugs 95% CI (rel)':>19s}  folds<0  t p")
    for m, r in sorted(o["models"].items(), key=lambda kv: kv[1]["rmse"]):
        tag = " *best" if m == o["best_model"] else ""
        print(f"  {m:30s} {r['rmse']:7.4f} {r['delta']:+8.4f} {100*r['rel']:+6.1f}%  "
              f"[{100*r['ci_rows_rel'][0]:+6.1f}, {100*r['ci_rows_rel'][1]:+6.1f}]%  "
              f"[{100*r['ci_drugs_rel'][0]:+6.1f}, {100*r['ci_drugs_rel'][1]:+6.1f}]%  "
              f"{r['folds_model_better']}/{o['folds']}  {r['t_p']:.3g}{tag}")


# ---------------------------------------------------------------- self-test
def self_test() -> int:
    rng = np.random.default_rng(1)
    fails = 0

    def check(name, ok):
        nonlocal fails
        print(("  ok   " if ok else "  FAIL ") + name)
        fails += 0 if ok else 1

    F, U = 3, 4000
    y = rng.normal(size=U)
    groups = rng.integers(0, 40, U)
    mask = (rng.random((F, U)) > 0.1).astype(float)  # folds score different rows
    floor = y + rng.normal(scale=0.5, size=(F, U))
    sq_f = sqres(floor, y, mask)
    d, r = boot_margin(sq_f, sq_f, mask, None, 200, np.random.default_rng(0))
    check("same predictions: every draw is 0", np.all(d == 0) and np.all(r == 0))
    worse = y + rng.normal(scale=0.8, size=(F, U))
    sq_w = sqres(worse, y, mask)
    for g, lbl in ((None, "rows"), (groups, "drugs")):
        d, _ = boot_margin(sq_w, sq_f, mask, g, 300, np.random.default_rng(0))
        check(f"worse model, {lbl}: CI above 0", ci(d)[0] > 0)
    point = fold_rmse(sq_w, mask).mean() - fold_rmse(sq_f, mask).mean()
    ones = np.ones(U)
    w1 = fold_rmse(sq_w, mask, ones).mean() - fold_rmse(sq_f, mask, ones).mean()
    check("unit weights reproduce the point estimate", abs(point - w1) < 1e-12)
    # per-fold rows respected: a fold's RMSE ignores rows outside its mask
    direct = np.mean([np.sqrt(np.mean((worse[j] - y)[mask[j] > 0] ** 2)) for j in range(F)])
    check("per-fold rows: matches a direct per-fold computation",
          abs(direct - fold_rmse(sq_w, mask).mean()) < 1e-12)
    gw = [group_sums(a, groups, 40) for a in (sq_w, mask)]
    pc = np.sqrt(gw[0].sum(1) / gw[1].sum(1)).mean()
    check("group sums reproduce the point estimate",
          abs(pc - fold_rmse(sq_w, mask).mean()) < 1e-12)
    shift = rng.normal(scale=0.6, size=40)[groups]
    sq_c = sqres(y + shift + rng.normal(scale=0.5, size=(F, U)), y, mask)
    d_rows, _ = boot_margin(sq_c, sq_f, mask, None, 300, np.random.default_rng(0))
    d_drug, _ = boot_margin(sq_c, sq_f, mask, groups, 300, np.random.default_rng(0))
    check("drug-shifted error: drug-cluster CI wider than row CI",
          np.ptp(ci(d_drug)) > np.ptp(ci(d_rows)))
    n = 7
    print(f"self-test: {n - fails}/{n}")
    return 1 if fails else 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run_dir", type=Path, nargs="?")
    ap.add_argument("--test")
    ap.add_argument("--n-boot", type=int, default=2000)
    ap.add_argument("--lf-seeds", type=int, default=5)
    ap.add_argument("--json", type=Path)
    ap.add_argument("--self-test", action="store_true")
    a = ap.parse_args()
    if a.self_test:
        return self_test()
    if a.run_dir is None or a.test is None:
        ap.error("run_dir 와 --test 가 필요하다")
    o = run(a.run_dir, a.test, a.n_boot, a.lf_seeds)
    emit(o)
    if a.json:
        a.json.write_text(json.dumps(o, indent=1, ensure_ascii=False))
        print(f"\njson -> {a.json}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
