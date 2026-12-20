#!/usr/bin/env python
"""
Does a transferred model beat the target-study local floor once it is GIVEN the
same target labels to calibrate on?  The paper's headline compares a
target-study out-of-fold local floor (uses target labels) against a transferred
model (does not).  A reviewer will ask whether that is fair.  This script
answers the fair version of the question with an experiment, on identical rows,
identical folds, identical bootstrap.

    python 30_xs_calibrated_transfer.py --self-test
    python 30_xs_calibrated_transfer.py            # all 5 directions from the
                                                   # 27 run (xs_localfloor_boot)
    python 30_xs_calibrated_transfer.py <run_dir> --test <STUDY> [--n-boot 2000]

NOTHING is trained here (no GPU): every transferred prediction is read from the
saved cross-study files, exactly the rows and folds 27 uses (load_direction is
imported from 27, local_floor_preds / MeanEffects from 16 / 03 -- not copied).

MAIN RESULT -- the nested incremental model.
  Fit, on the target labels, in the SAME out-of-fold folds the local floor uses:

      y_hat = mu + a_c + b_d + beta * g          (g = transferred prediction)

  g is CENTERED on the fit rows (its fit-fold mean is subtracted) so beta is
  identified from the VARIATION of g only -- the transferred model's own mean
  level is absorbed by mu, not smuggled into beta.  mu, a_c, b_d and beta are
  fit together with 03's count-shrinkage rule.  The local floor is exactly this
  model with beta = 0, so the two are NESTED: RMSE(beta=0) - RMSE(nested) and
  the estimate of beta are the incremental value of the transferred feature,
  isolated.  beta ~ 0 (or no RMSE drop) means the transferred model adds nothing
  beyond the target study's own additive cell/drug effects, even on equal label
  footing.

SECONDARY (strawman guards):
  raw    -- the transferred prediction uncalibrated (the paper's current comparison).
  affine -- a + b*g (global intercept + slope on the target labels).
  drug   -- affine, then subtract a shrunk per-drug residual mean.
  drug_cell -- affine, then subtract target-label cell+drug mean effects
               (03's MeanEffects on the residual).  Kept as a secondary form;
               its mean-effect term can absorb the transfer signal, which is why
               the nested model above is the primary, non-circular comparison.

Reported per direction x model: beta, the OOF RMSE drop vs beta=0, the relative
gap to the local floor, and a drug-cluster paired bootstrap 95% CI (B=2000),
plus a seen/unseen-drug split (seen = the drug was in the source training study,
where transfer should help most).  Expression-scale-mismatch directions mark
feature-using models as diagnostic, exactly as 16/27 do.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
m27 = importlib.import_module("27_xs_localfloor_boot")
m16 = m27.m16
m03 = importlib.import_module("03_train_meanfx")

CELL, DRUG, Y, YHAT = m27.CELL, m27.DRUG, m27.Y, m27.YHAT
FLOOR_MODEL = m27.FLOOR_MODEL
N_FOLDS = m16.LOCAL_FLOOR_FOLDS
LF_SEED = m16.LOCAL_FLOOR_SEED
LAM = 5.0                       # 03's default count-shrinkage lambda
STAGES = ("raw", "affine", "drug", "drug_cell", "nested")


# --------------------------------------------------------------------------- #
# out-of-fold assignment -- byte-identical to 16.local_floor_preds
# --------------------------------------------------------------------------- #
def inner_folds(n: int, n_folds: int = N_FOLDS, seed: int = LF_SEED) -> np.ndarray:
    """Row-level round-robin fold id, assigned exactly as local_floor_preds."""
    fold = np.empty(n, dtype=int)
    fold[np.random.default_rng(seed).permutation(n)] = np.arange(n) % n_folds
    return fold


# --------------------------------------------------------------------------- #
# the fit functions (pure -- unit-tested by --self-test)
# --------------------------------------------------------------------------- #
def affine_fit(y: np.ndarray, g: np.ndarray):
    """Least-squares a + b*g.  Degenerate (constant g) -> b=0, a=mean(y) via the
    minimum-norm lstsq solution, so a constant transfer prediction collapses to
    predicting the target mean."""
    X = np.column_stack([np.ones_like(g, dtype=np.float64), g.astype(np.float64)])
    coef, *_ = np.linalg.lstsq(X, y.astype(np.float64), rcond=None)
    return float(coef[0]), float(coef[1])


def shrunk_group_mean(r: np.ndarray, code: np.ndarray, k: int, lam: float = LAM) -> np.ndarray:
    """Count-shrunk per-group mean of r (03's rule): sum_r / (n + lam); unseen
    group -> 0."""
    s = np.bincount(code, weights=r.astype(np.float64), minlength=k)
    n = np.bincount(code, minlength=k).astype(np.float64)
    return s / (n + lam)


def fit_nested(y: np.ndarray, cell: np.ndarray, drug: np.ndarray,
               n_cells: int, n_drugs: int, g: np.ndarray | None = None,
               lam: float = LAM, n_iter: int = 50):
    """mu + a_c + b_d + beta * (g - g_mean), fit together with count shrinkage.

    g=None reproduces 03.MeanEffects.fit exactly (float64).  g given: beta is a
    ridge update on the centered g; a constant g has g_centered == 0 so beta is
    forced to 0 and the fit is the pure mean-effects floor.  Returns
    (mu, a, b, beta, g_mean)."""
    y = y.astype(np.float64)
    mu = float(y.mean())
    a = np.zeros(n_cells, dtype=np.float64)
    b = np.zeros(n_drugs, dtype=np.float64)
    n_c = np.bincount(cell, minlength=n_cells).astype(np.float64)
    n_d = np.bincount(drug, minlength=n_drugs).astype(np.float64)
    if g is None:
        gc = None
        beta = 0.0
        g_mean = 0.0
    else:
        g_mean = float(np.mean(g))                     # centered on the fit rows
        gc = g.astype(np.float64) - g_mean
        beta = 0.0
    bt = 0.0
    for _ in range(n_iter):
        off = (beta * gc) if gc is not None else 0.0
        r = y - mu - b[drug] - off
        a = np.bincount(cell, weights=r, minlength=n_cells) / (n_c + lam)
        r = y - mu - a[cell] - off
        b = np.bincount(drug, weights=r, minlength=n_drugs) / (n_d + lam)
        if gc is not None:
            r = y - mu - a[cell] - b[drug]
            beta = float((gc @ r) / (gc @ gc + lam))   # ridge; gc==0 -> beta=0
            bt = beta
    return mu, a, b, bt, g_mean


def predict_stage(stage, y_tr, g_tr, cc_tr, dc_tr, nC, nD, g_te, cc_te, dc_te):
    """Out-of-fold calibrated prediction for the test rows of one inner fold.
    Returns (pred_te, beta) -- beta is float('nan') except for 'nested'."""
    g_tr = g_tr.astype(np.float64)
    g_te = g_te.astype(np.float64)
    if stage == "raw":
        return g_te.copy(), float("nan")
    a0, b0 = affine_fit(y_tr, g_tr)
    aff_te = a0 + b0 * g_te
    if stage == "affine":
        return aff_te, float("nan")
    aff_tr = a0 + b0 * g_tr
    r_tr = y_tr.astype(np.float64) - aff_tr
    if stage == "drug":
        bd = shrunk_group_mean(r_tr, dc_tr, nD)
        return aff_te + bd[dc_te], float("nan")
    if stage == "drug_cell":
        me = m03.MeanEffects.fit(r_tr, cc_tr, dc_tr, nC, nD, lam=LAM)
        return aff_te + me.offset(cc_te, dc_te).astype(np.float64), float("nan")
    if stage == "nested":
        mu, a, b, beta, gmean = fit_nested(y_tr, cc_tr, dc_tr, nC, nD, g=g_tr)
        return mu + a[cc_te] + b[dc_te] + beta * (g_te - gmean), beta
    raise ValueError(stage)


# --------------------------------------------------------------------------- #
# apply a stage out-of-fold within every evaluation fold (local-floor folds)
# --------------------------------------------------------------------------- #
def calibrate(stage, y, cells, drugs, mask, g_full, seed: int = LF_SEED):
    """(folds, U) out-of-fold calibrated predictions, nan outside each fold's
    rows; and, for 'nested', the per-eval-fold beta list."""
    F, U = mask.shape
    out = np.full((F, U), np.nan)
    betas: list[float] = []
    for j in range(F):
        pos = np.flatnonzero(mask[j])
        yj = y[pos].astype(np.float64)
        gj = g_full[j, pos].astype(np.float64)
        cc, _ = pd.factorize(cells[pos], sort=True)
        dc, _ = pd.factorize(drugs[pos], sort=True)
        nC, nD = int(cc.max()) + 1, int(dc.max()) + 1
        fold = inner_folds(len(pos), seed=seed)
        pred = np.full(len(pos), np.nan)
        bsum, bn = 0.0, 0
        for k in range(N_FOLDS):
            tr = fold != k
            te = ~tr
            if not tr.any() or not te.any():
                continue
            p, beta = predict_stage(stage, yj[tr], gj[tr], cc[tr], dc[tr], nC, nD,
                                    gj[te], cc[te], dc[te])
            pred[te] = p
            if stage == "nested" and np.isfinite(beta):
                bsum += beta * te.sum()
                bn += int(te.sum())
        if np.isnan(pred).any():
            raise SystemExit(f"calibrate {stage}: fold {j} 에 예측 안 된 행이 남았다")
        out[j, pos] = pred
        if stage == "nested":
            betas.append(bsum / bn if bn else float("nan"))
    return out, betas


# --------------------------------------------------------------------------- #
# vectorized paired bootstrap (27's scheme, all draws at once)
# --------------------------------------------------------------------------- #
def boot_ci_vec(sq_m, sq_f, mask, groups, n_boot, seed=0):
    """95% CI of the fold-averaged relative margin (model vs floor) and of the
    absolute delta, by a paired bootstrap of the resampling unit.

    Same scheme as 27.boot_margin -- model and floor get the same draw, every
    fold gets the same draw -- but every draw is taken at once and combined with
    matrix products instead of a Python loop (27.boot_margin is O(n_boot) python
    iterations; at B=2000 x 5 directions x 8 models that dominates the run). The
    draws differ from 27's sequential-scalar draws, so this is not used to
    reproduce a 27 number; the calibrated comparisons here are new. Seeded, so a
    server re-run reproduces it. groups=None -> rows are the unit."""
    if groups is None:
        um, uf, uc = sq_m, sq_f, mask
    else:
        k = int(groups.max()) + 1
        um = m27.group_sums(sq_m, groups, k)
        uf = m27.group_sums(sq_f, groups, k)
        uc = m27.group_sums(mask, groups, k)
    k = um.shape[1]
    rng = np.random.default_rng(seed)
    W = rng.multinomial(k, np.full(k, 1.0 / k), size=n_boot).astype(float)   # (B, k)
    NM, NF, DEN = um @ W.T, uf @ W.T, uc @ W.T                               # (folds, B)
    ok = DEN > 0
    safe = np.where(ok, DEN, 1.0)
    RM = np.where(ok, np.sqrt(NM / safe), 0.0)
    RF = np.where(ok, np.sqrt(NF / safe), 0.0)
    cnt = ok.sum(axis=0)
    good = cnt > 0
    rm = RM.sum(axis=0)[good] / cnt[good]
    rf = RF.sum(axis=0)[good] / cnt[good]
    d = rm - rf
    rel = d / rf
    return ([float(np.percentile(rel, 2.5)), float(np.percentile(rel, 97.5))],
            [float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5))])


# --------------------------------------------------------------------------- #
# source-study drugs -> seen / unseen split of the target rows
# --------------------------------------------------------------------------- #
def source_drugs(run_dir: Path) -> set:
    """Drugs the source (train) study trained on, from its within-study
    prediction files.  A target drug is 'seen' iff it is in this set."""
    mode_dir = m16.find_mode_dirs(run_dir)[0]
    seen: set = set()
    for md in sorted(p for p in mode_dir.iterdir() if p.is_dir()):
        pd_dir = md / "predictions"
        if not pd_dir.is_dir():
            continue
        for f in sorted(pd_dir.glob("predictions_split_*.csv")):
            d = m16.read(f)
            if d is not None:
                seen |= set(d[DRUG].astype(str).to_numpy())
    return seen


# --------------------------------------------------------------------------- #
# per-direction run
# --------------------------------------------------------------------------- #
def rmse_of(sq, mask):
    return float(m27.fold_rmse(sq, mask).mean())


def run_direction(run_dir: Path, test: str, n_boot: int) -> dict:
    train, mode, models, y, cells, drugs, mask, preds, info = m27.load_direction(run_dir, test)
    F, U = mask.shape
    drug_codes, _ = pd.factorize(drugs, sort=True)
    scale_bad = m16.scale_mismatch(train, test)

    # seen / unseen (source training drugs)
    src = source_drugs(run_dir)
    seen_row = np.array([str(d) in src for d in drugs], dtype=bool)

    # local floor (27's exact float32 mean-effects, same inner folds)
    lf = m27.local_floor(y, cells, drugs, mask, seed=LF_SEED)
    sq_lf = m27.sqres(lf, y, mask)
    lf_rmse = rmse_of(sq_lf, mask)

    def subset_rmse(sq, keep):
        mk = mask * keep[None, :]
        denom = mk.sum(axis=1)
        good = denom > 0                       # skip folds with no subset rows
        if not good.any():
            return float("nan")
        per = np.sqrt((sq * mk)[good].sum(axis=1) / denom[good])
        return float(per.mean())

    out = {
        "run_dir": str(run_dir), "train": train, "test": test, "mode": mode,
        **info, "n_drugs": int(drug_codes.max()) + 1,
        "n_cells": int(pd.Series(cells).nunique()), "n_boot": n_boot,
        "scale_mismatch": scale_bad, "lambda": LAM, "n_folds": N_FOLDS,
        "lf_seed": LF_SEED, "stages": list(STAGES),
        "local_floor_rmse": lf_rmse,
        "n_seen_rows": int(seen_row.sum()), "n_unseen_rows": int((~seen_row).sum()),
        "local_floor_rmse_seen": subset_rmse(sq_lf, seen_row),
        "local_floor_rmse_unseen": subset_rmse(sq_lf, ~seen_row),
        "models": {},
    }
    # 27's best-model rule (lowest raw transferred RMSE; exclude floor and, under
    # a scale mismatch, feature-using models)
    raw_rmse = {m: rmse_of(m27.sqres(preds[m], y, mask), mask) for m in models}
    cand = [m for m in models if m != FLOOR_MODEL
            and not (scale_bad and m16.uses_features(m))]
    out["best_model"] = min(cand, key=raw_rmse.get) if cand else None

    for m in models:
        g_full = preds[m]
        rec = {"diagnostic": bool(scale_bad and m16.uses_features(m)),
               "raw_rmse": raw_rmse[m], "stage": {}}
        sq_by_stage = {}
        for stage in STAGES:
            cal, betas = calibrate(stage, y, cells, drugs, mask, g_full)
            sq = m27.sqres(cal, y, mask)
            sq_by_stage[stage] = sq
            r = rmse_of(sq, mask)
            srec = {
                "rmse": r, "rel_to_floor": r / lf_rmse - 1.0,
                "per_fold_rmse": m27.fold_rmse(sq, mask).tolist(),
                "rmse_seen": subset_rmse(sq, seen_row),
                "rmse_unseen": subset_rmse(sq, ~seen_row),
            }
            if stage == "nested":
                srec["beta_per_fold"] = betas
                srec["beta_mean"] = float(np.mean(betas))
                srec["rmse_drop_vs_floor"] = lf_rmse - r      # incremental value
            rec["stage"][stage] = srec

        # paired drug-cluster bootstrap vs the local floor (B=2000), Table-4 style
        for stage in STAGES:
            rel_ci, d_ci = boot_ci_vec(sq_by_stage[stage], sq_lf, mask, drug_codes, n_boot)
            per_fold = m27.fold_rmse(sq_by_stage[stage], mask) - m27.fold_rmse(sq_lf, mask)
            rec["stage"][stage]["ci_drugs_rel"] = rel_ci
            rec["stage"][stage]["ci_drugs_delta"] = d_ci
            rec["stage"][stage]["folds_better"] = int((per_fold < 0).sum())
        # the row-unit interval too, for the main (nested) comparison
        rec["stage"]["nested"]["ci_rows_rel"] = boot_ci_vec(
            sq_by_stage["nested"], sq_lf, mask, None, n_boot)[0]
        # seen/unseen drug-cluster bootstrap for the nested model. Restrict to the
        # subset's COLUMNS and re-factorize its drugs, so the bootstrap resamples
        # only drug clusters that actually have rows (resampling the full drug set
        # on a subset leaves empty clusters, and a draw of only-empty clusters is
        # an undefined fold mean).
        for lbl, keep in (("seen", seen_row), ("unseen", ~seen_row)):
            cols = np.flatnonzero(keep)
            if len(cols) == 0 or mask[:, cols].sum() == 0:
                continue
            sub_dc, _ = pd.factorize(drugs[cols], sort=True)
            rec["stage"]["nested"][f"ci_drugs_rel_{lbl}"] = boot_ci_vec(
                sq_by_stage["nested"][:, cols], sq_lf[:, cols], mask[:, cols], sub_dc, n_boot)[0]
        out["models"][m] = rec
    return out


# --------------------------------------------------------------------------- #
# text + markdown emitters
# --------------------------------------------------------------------------- #
def emit_txt(o: dict) -> str:
    L = [f"===== {o['train']} {o['mode']} -> {o['test']}  ({o['run_dir']}) =====",
         f"rows/fold {min(o['rows_per_fold']):,}-{max(o['rows_per_fold']):,} "
         f"(union {o['union_rows']:,}) · 약물 {o['n_drugs']} (seen {o['n_seen_rows']:,}행 / "
         f"unseen {o['n_unseen_rows']:,}행) · fold {o['folds']} · bootstrap {o['n_boot']}",
         f"local floor RMSE {o['local_floor_rmse']:.4f}  "
         f"(seen {o['local_floor_rmse_seen']:.4f} / unseen {o['local_floor_rmse_unseen']:.4f})"]
    if o["scale_mismatch"]:
        L.append("  발현 스케일 불일치 — 피처 사용 모델은 진단용(diagnostic)으로 표시")
    L.append(f"  {'model':30s} {'stage':9s} {'RMSE':>7s} {'rel%':>7s} {'beta':>7s} "
             f"{'drop':>8s}  {'drugs 95% CI rel':>18s}")
    for m, rec in sorted(o["models"].items(), key=lambda kv: kv[1]["stage"]["raw"]["rmse"]):
        tag = " *best" if m == o["best_model"] else (" !diag" if rec["diagnostic"] else "")
        for stage in STAGES:
            s = rec["stage"][stage]
            beta = s.get("beta_mean", float("nan"))
            drop = s.get("rmse_drop_vs_floor", float("nan"))
            ci = s.get("ci_drugs_rel")
            cis = f"[{100*ci[0]:+6.1f},{100*ci[1]:+6.1f}]" if ci else " " * 18
            L.append(f"  {m if stage=='raw' else '':30s} {stage:9s} {s['rmse']:7.4f} "
                     f"{100*s['rel_to_floor']:+6.1f}% "
                     f"{beta:7.3f} {drop:+8.4f}  {cis}{tag if stage=='nested' else ''}")
    return "\n".join(L)


def summary_md(results: list[dict]) -> str:
    L = ["# Calibrated transfer vs the target-study local floor",
         "",
         "_generated by 30_xs_calibrated_transfer.py_  ",
         "Main result: the **nested** model `y = mu + a_c + b_d + beta*g` fit on the "
         "target labels in the local-floor out-of-fold folds. `beta` and the OOF RMSE "
         "drop vs `beta=0` (the local floor) isolate the incremental value of the "
         "transferred prediction `g`. `raw`/`affine`/`drug`/`drug_cell` are secondary.",
         "",
         "## Best transferred model per direction (nested is the primary row)",
         "",
         "| direction | best model | local floor | raw rel% | nested rel% | beta | "
         "RMSE drop | nested drugs 95% CI rel% |",
         "|---|---|---:|---:|---:|---:|---:|---|"]
    for o in results:
        bm = o["best_model"]
        if bm is None:
            L.append(f"| {o['train']}→{o['test']} | (none, scale mismatch) | "
                     f"{o['local_floor_rmse']:.4f} | | | | | |")
            continue
        rec = o["models"][bm]
        raw = rec["stage"]["raw"]
        nes = rec["stage"]["nested"]
        ci = nes.get("ci_drugs_rel", [float('nan'), float('nan')])
        L.append(f"| {o['train']}→{o['test']} | {bm} | {o['local_floor_rmse']:.4f} | "
                 f"{100*raw['rel_to_floor']:+.1f}% | {100*nes['rel_to_floor']:+.1f}% | "
                 f"{nes['beta_mean']:.3f} | {nes['rmse_drop_vs_floor']:+.4f} | "
                 f"[{100*ci[0]:+.1f}, {100*ci[1]:+.1f}]% |")
    L += ["",
          "rel% = model RMSE / local-floor RMSE − 1 (Table 4 definition); positive = "
          "worse than the floor. RMSE drop = local-floor RMSE − nested RMSE; ≈0 or "
          "beta≈0 means the transferred feature adds nothing beyond the target "
          "study's additive cell/drug effects, even on equal label footing.",
          "",
          "## Seen vs unseen drugs (nested, drug-cluster 95% CI rel%)", "",
          "| direction | model | seen rel% | seen CI | unseen rel% | unseen CI |",
          "|---|---|---:|---|---:|---|"]
    for o in results:
        bm = o["best_model"]
        if bm is None:
            continue
        nes = o["models"][bm]["stage"]["nested"]
        lf, lfs, lfu = o["local_floor_rmse"], o["local_floor_rmse_seen"], o["local_floor_rmse_unseen"]
        sr = nes["rmse_seen"] / lfs - 1 if lfs == lfs else float("nan")
        ur = nes["rmse_unseen"] / lfu - 1 if lfu == lfu else float("nan")
        cs = nes.get("ci_drugs_rel_seen", [float('nan')] * 2)
        cu = nes.get("ci_drugs_rel_unseen", [float('nan')] * 2)
        L.append(f"| {o['train']}→{o['test']} | {bm} | {100*sr:+.1f}% | "
                 f"[{100*cs[0]:+.1f}, {100*cs[1]:+.1f}]% | {100*ur:+.1f}% | "
                 f"[{100*cu[0]:+.1f}, {100*cu[1]:+.1f}]% |")
    return "\n".join(L) + "\n"


# --------------------------------------------------------------------------- #
# self-test (all synthetic)
# --------------------------------------------------------------------------- #
def _synth(rng, n=4000, nC=60, nD=40):
    cell = rng.integers(0, nC, n)
    drug = rng.integers(0, nD, n)
    a = rng.normal(scale=0.7, size=nC)
    b = rng.normal(scale=0.7, size=nD)
    y = 0.3 + a[cell] + b[drug] + rng.normal(scale=0.4, size=n)
    return y, cell, drug, nC, nD


def self_test() -> int:
    fails = 0

    def check(name, ok):
        nonlocal fails
        print(("  ok   " if ok else "  FAIL ") + name)
        fails += 0 if ok else 1

    rng = np.random.default_rng(7)

    # 1. inner_folds + our beta=0 fit reproduce 16.local_floor_preds exactly.
    y, cell, drug, nC, nD = _synth(rng)
    df = pd.DataFrame({CELL: [f"c{c}" for c in cell], DRUG: [f"d{d}" for d in drug], Y: y})
    lf_ref = m16.local_floor_preds(df, seed=LF_SEED)
    fold = inner_folds(len(y), seed=LF_SEED)
    cc, _ = pd.factorize(df[CELL], sort=True)
    dc, _ = pd.factorize(df[DRUG], sort=True)
    lf_mine = np.full(len(y), np.nan)
    for k in range(N_FOLDS):
        tr = fold != k
        me = m03.MeanEffects.fit(y[tr], cc[tr], dc[tr], nC, nD, lam=LAM)
        lf_mine[~tr] = me.offset(cc[~tr], dc[~tr])
    check("inner_folds + MeanEffects == 16.local_floor_preds (fold split & fit reused)",
          np.allclose(lf_mine, lf_ref, atol=0, rtol=0))

    # nested(beta=0) == 03.MeanEffects.fit (float tolerance: we keep float64)
    mu, a, b, beta, gm = fit_nested(y, cc, dc, nC, nD, g=None)
    me = m03.MeanEffects.fit(y, cc, dc, nC, nD, lam=LAM)
    check("nested(g=None) reproduces 03.MeanEffects (beta=0)",
          beta == 0.0 and np.allclose(mu + a[cc] + b[dc],
                                      me.offset(cc, dc).astype(np.float64), atol=1e-5))

    # 2. no leakage: changing one row's y never moves that row's nested prediction.
    g = y + rng.normal(scale=0.3, size=len(y))
    mask = np.ones((1, len(y)))
    cal0, _ = calibrate("nested", y, np.array([f"c{c}" for c in cell]),
                        np.array([f"d{d}" for d in drug]), mask, g[None, :])
    i = 123
    y2 = y.copy(); y2[i] += 50.0
    cal1, _ = calibrate("nested", y2, np.array([f"c{c}" for c in cell]),
                        np.array([f"d{d}" for d in drug]), mask, g[None, :])
    check("no leakage: a row's own y does not enter its nested prediction",
          abs(cal0[0, i] - cal1[0, i]) < 1e-9)

    # 3. constant g -> nested collapses to the local floor exactly.
    gconst = np.full(len(y), 3.14)
    cal_c, betas_c = calibrate("nested", y, np.array([f"c{c}" for c in cell]),
                               np.array([f"d{d}" for d in drug]), mask, gconst[None, :])
    lf_floor = m27.local_floor(y, np.array([f"c{c}" for c in cell]),
                               np.array([f"d{d}" for d in drug]), mask, seed=LF_SEED)
    check("constant g: beta==0 and nested == local floor (no injected signal)",
          abs(betas_c[0]) < 1e-12 and np.allclose(cal_c[0], lf_floor[0], atol=1e-5))

    # 7. shuffled g -> beta ~ 0 and nested RMSE ~ local floor (no information).
    g_shuf = g.copy()
    rng.shuffle(g_shuf)
    cal_s, betas_s = calibrate("nested", y, np.array([f"c{c}" for c in cell]),
                               np.array([f"d{d}" for d in drug]), mask, g_shuf[None, :])
    r_s = rmse_of(m27.sqres(cal_s, y, mask), mask)
    r_f = rmse_of(m27.sqres(lf_floor, y, mask), mask)
    check("shuffled g: |beta| small and nested RMSE ~ local floor (tie not forced)",
          abs(np.mean(betas_s)) < 0.05 and abs(r_s - r_f) < 0.01)

    # 4. positive control: g carries the true signal -> beta clearly > 0, lower RMSE.
    y4, c4, d4, nC4, nD4 = _synth(rng)
    g4 = y4 + rng.normal(scale=0.25, size=len(y4))        # real signal + noise
    cs = np.array([f"c{c}" for c in c4]); ds = np.array([f"d{d}" for d in d4])
    m1 = np.ones((1, len(y4)))
    cal4, betas4 = calibrate("nested", y4, cs, ds, m1, g4[None, :])
    lf4 = m27.local_floor(y4, cs, ds, m1, seed=LF_SEED)
    sq4 = m27.sqres(cal4, y4, m1); sqf4 = m27.sqres(lf4, y4, m1)
    dc4, _ = pd.factorize(d4, sort=True)
    _, rel4 = m27.boot_margin(sq4, sqf4, m1, dc4, 400, np.random.default_rng(0))
    check("positive control: beta >> 0 and nested beats floor (CI rel < 0)",
          np.mean(betas4) > 0.3 and m27.ci(rel4)[1] < 0)

    # 5. eval rows/mask identical to 27: raw stage RMSE == 27's model RMSE.
    Fm, Um = 3, 3000
    yb = rng.normal(size=Um)
    maskb = (rng.random((Fm, Um)) > 0.1).astype(float)
    predb = yb + rng.normal(scale=0.5, size=(Fm, Um))
    cells_b = np.array([f"c{c}" for c in rng.integers(0, 50, Um)])
    drugs_b = np.array([f"d{d}" for d in rng.integers(0, 30, Um)])
    cal_raw, _ = calibrate("raw", yb, cells_b, drugs_b, maskb, predb)
    r_raw = m27.fold_rmse(m27.sqres(cal_raw, yb, maskb), maskb)
    r_27 = m27.fold_rmse(m27.sqres(predb, yb, maskb), maskb)
    check("raw stage uses 27's exact eval rows/mask (RMSE identical to 27)",
          np.allclose(r_raw, r_27, atol=0))

    # 6. affine a,b == least squares (np.polyfit).
    gg = rng.normal(size=500); yy = 1.7 + 2.3 * gg + rng.normal(scale=0.1, size=500)
    a0, b0 = affine_fit(yy, gg)
    pb, pa = np.polyfit(gg, yy, 1)
    check("affine (a,b) == least-squares solution", abs(a0 - pa) < 1e-9 and abs(b0 - pb) < 1e-9)

    # 9-10. vectorized bootstrap: identical model/floor -> margin is 0 on every
    # draw; a uniformly worse model -> relative CI strictly above 0.
    Fb, Ub = 3, 3000
    yb2 = rng.normal(size=Ub)
    mb = (rng.random((Fb, Ub)) > 0.1).astype(float)
    grp = rng.integers(0, 40, Ub)
    floorp = yb2 + rng.normal(scale=0.5, size=(Fb, Ub))
    worsep = yb2 + rng.normal(scale=0.9, size=(Fb, Ub))
    sqf = m27.sqres(floorp, yb2, mb)
    sqw = m27.sqres(worsep, yb2, mb)
    rel0, d0 = boot_ci_vec(sqf, sqf, mb, grp, 300)
    check("boot_ci_vec: identical model==floor -> CI is 0",
          abs(rel0[0]) < 1e-9 and abs(rel0[1]) < 1e-9 and abs(d0[0]) < 1e-9)
    relw, _ = boot_ci_vec(sqw, sqf, mb, grp, 400)
    check("boot_ci_vec: a worse model has drug-cluster rel CI above 0", relw[0] > 0)

    n = 10
    print(f"\nself-test: {n - fails}/{n}")
    return 1 if fails else 0


# --------------------------------------------------------------------------- #
# driver
# --------------------------------------------------------------------------- #
def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def directions_from_27(root: Path):
    """The 5 directions the 27 run used, read from its json outputs."""
    d = root / "results" / "xs_localfloor_boot_20261211"
    out = []
    for f in sorted(d.glob("*.json")):
        j = json.loads(f.read_text())
        out.append((root / j["run_dir"], j["test"], f))
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run_dir", type=Path, nargs="?")
    ap.add_argument("--test")
    ap.add_argument("--root", type=Path,
                    default=Path(os.environ.get("DRP_ROOT", str(Path.home() / "drp"))))
    ap.add_argument("--n-boot", type=int, default=2000)
    ap.add_argument("--out", type=Path, help="output dir (default: timestamped)")
    ap.add_argument("--self-test", action="store_true")
    a = ap.parse_args()
    if a.self_test:
        return self_test()

    if a.run_dir is not None and a.test is not None:
        directions = [(a.run_dir, a.test, None)]
    else:
        directions = directions_from_27(a.root)
    if not directions:
        sys.exit("방향을 찾지 못했다 (run_dir/--test 를 주거나 27 json 이 있어야 한다)")

    ts = time.strftime("%Y%m%d_%H%M%S")
    outdir = a.out or (a.root / "results" / f"xs_calibrated_transfer_{ts}")
    outdir.mkdir(parents=True, exist_ok=True)

    inputs: list[tuple[str, int, str]] = []
    results = []
    t0 = time.time()
    for run_dir, test, jf in directions:
        print(f"\n### {run_dir.name} -> {test}")
        o = run_direction(run_dir, test, a.n_boot)
        results.append(o)
        name = f"{o['train']}_to_{o['test']}"
        (outdir / f"{name}.json").write_text(json.dumps(o, indent=1, ensure_ascii=False))
        txt = emit_txt(o)
        print(txt)
        (outdir / f"{name}.txt").write_text(txt + "\n", encoding="utf-8")
        if jf is not None:
            inputs.append((str(jf), jf.stat().st_size, sha256(jf)))

    (outdir / "summary.md").write_text(summary_md(results), encoding="utf-8")

    # provenance: sha256 of the script and the direction jsons, for a server re-run check
    inputs.append((str(Path(__file__).resolve()), Path(__file__).stat().st_size,
                   sha256(Path(__file__).resolve())))
    man = ["# inputs (sha256)  —  for verifying a server re-run",
           "# file  bytes  sha256"]
    for p, n, h in inputs:
        man.append(f"{p}  {n}  {h}")
    (outdir / "inputs_sha256.txt").write_text("\n".join(man) + "\n", encoding="utf-8")

    print(f"\n산출 -> {outdir}  ({time.time()-t0:.0f}s)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
