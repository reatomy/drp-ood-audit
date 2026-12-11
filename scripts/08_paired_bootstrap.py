#!/usr/bin/env python
"""
Does Step C actually beat its own naive floor? Paired bootstrap over seeds.

    08_paired_bootstrap.py <results_dir> --mode LDO

Reads every preds_<MODE>_seed*.npz that 03_train_meanfx.py wrote and answers
two different questions, which are easy to confuse:

  1. WITHIN a seed -- on this test set, is the model's advantage larger than
     the sampling noise of the test set itself? Resample the test set with
     replacement, recompute both models on the SAME resample, and look at the
     distribution of the difference. Pairing matters: the two models see
     identical rows in every replicate, so the shared difficulty of those rows
     cancels out and the comparison is far tighter than two separate CIs.

  2. ACROSS seeds -- each seed is a different split AND a different init, so
     the spread over seeds is the honest answer to "would this hold if I had
     split the data differently?". A win on one seed means very little.

Resampling unit matters for grouped metrics. RMSE resamples rows. Per-drug
correlation averages over drugs, so its bootstrap resamples DRUGS (a cluster
bootstrap); resampling rows there would understate the uncertainty, because
the drug means -- the thing the metric is built from -- would barely move.

Reported for each metric: the observed difference, a 95% percentile interval,
and P(model better), the fraction of replicates favouring the model. A interval
that straddles zero means no win, whatever the point estimate says.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from scipy import stats

RNG = np.random.default_rng(0)


def rmse(y: np.ndarray, p: np.ndarray) -> float:
    return float(np.sqrt(np.mean((p - y) ** 2)))


def grouped_r(y: np.ndarray, p: np.ndarray, g: np.ndarray, min_n: int = 5) -> float:
    """Mean per-group Pearson r, skipping groups too small or with no variance."""
    out = []
    order = np.argsort(g, kind="stable")
    gs = g[order]
    for sl in np.split(order, np.flatnonzero(np.diff(gs)) + 1):
        if len(sl) < min_n:
            continue
        yy, pp = y[sl], p[sl]
        # np.unique, not std: a float32 std can underflow to 0 for data that
        # does vary, and can stay above the threshold for data that does not.
        # "Has at least two distinct values" is exactly the condition that
        # makes a correlation defined.
        if np.unique(yy).size < 2 or np.unique(pp).size < 2:
            continue
        out.append(float(np.corrcoef(yy, pp)[0, 1]))
    return float(np.mean(out)) if out else float("nan")


def boot_rows(y, a, b, stat, n_boot: int) -> np.ndarray:
    """Paired row bootstrap of stat(b) - stat(a)."""
    n = len(y)
    d = np.empty(n_boot)
    for i in range(n_boot):
        idx = RNG.integers(0, n, n)
        d[i] = stat(y[idx], b[idx]) - stat(y[idx], a[idx])
    return d


def boot_clusters(y, a, b, g, stat, n_boot: int) -> np.ndarray:
    """Paired CLUSTER bootstrap: resample whole groups, keep their rows together."""
    groups = np.unique(g)
    members = {k: np.flatnonzero(g == k) for k in groups}
    d = np.empty(n_boot)
    for i in range(n_boot):
        pick = RNG.choice(groups, len(groups), replace=True)
        idx = np.concatenate([members[k] for k in pick])
        # Re-label so repeated draws of one group stay separate groups.
        lab = np.concatenate([np.full(len(members[k]), j) for j, k in enumerate(pick)])
        d[i] = stat(y[idx], b[idx], lab) - stat(y[idx], a[idx], lab)
    return d


def summarize(d: np.ndarray, lower_is_better: bool) -> dict:
    """Three outcomes, not two. An interval entirely on the wrong side of zero
    means the model is significantly WORSE -- reporting that as merely
    'not significant' hides a real finding."""
    lo, hi = np.percentile(d, [2.5, 97.5])
    better = bool((hi < 0) if lower_is_better else (lo > 0))
    worse = bool((lo > 0) if lower_is_better else (hi < 0))
    p_better = float(np.mean(d < 0) if lower_is_better else np.mean(d > 0))
    return {"obs": float(np.mean(d)), "lo": float(lo), "hi": float(hi),
            "p_better": p_better, "significant": better,
            "worse": worse,
            "label": "유의하게 우세" if better else ("유의하게 열세" if worse else "불명확")}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("results_dir", type=Path)
    ap.add_argument("--mode", default="LDO", choices=["LPO", "LCO", "LDO"])
    ap.add_argument("--n-boot", type=int, default=2000)
    ap.add_argument("--min-n", type=int, default=5)
    ap.add_argument("--json", type=Path)
    args = ap.parse_args()

    files = sorted(args.results_dir.expanduser().glob(f"preds_{args.mode}_seed*.npz"))
    if not files:
        sys.exit(f"no preds_{args.mode}_seed*.npz under {args.results_dir}")
    print(f"{len(files)} seed(s) for {args.mode}: "
          f"{', '.join(f.stem.split('seed')[-1] for f in files)}\n")

    gr = lambda y, p, g: grouped_r(y, p, g, args.min_n)  # noqa: E731
    per_seed, rows = [], []

    for f in files:
        z = np.load(f, allow_pickle=True)
        y, nai, mod = z["y"], z["naive"], z["model"]
        drug, cell = z["drug"], z["cell"]
        seed = f.stem.split("seed")[-1]

        obs = {
            "rmse_naive": rmse(y, nai), "rmse_model": rmse(y, mod),
            "drug_r_naive": grouped_r(y, nai, drug, args.min_n),
            "drug_r_model": grouped_r(y, mod, drug, args.min_n),
        }
        # Under LCO every held-out cell line is unseen, so a_c shrinks to 0 and
        # the naive prediction is mu + b_d -- constant inside each drug group.
        # A correlation needs variance, so the baseline's per-drug r is
        # undefined by construction. That is an identity, not a failure, and
        # printing nan made it look like one. The model's own value still
        # exists; there is simply nothing to compare it against.
        drug_comparable = np.isfinite(obs["drug_r_naive"]) and np.isfinite(obs["drug_r_model"])
        bs = {"rmse": summarize(boot_rows(y, nai, mod, rmse, args.n_boot), True)}
        bs["drug_r"] = (summarize(boot_clusters(y, nai, mod, drug, gr, args.n_boot), False)
                        if drug_comparable else None)
        per_seed.append({"seed": seed, "n_test": int(len(y)), **obs, "bootstrap": bs})
        rows.append((obs["rmse_model"] - obs["rmse_naive"],
                     obs["drug_r_model"] - obs["drug_r_naive"]))

        print(f"--- seed {seed}  ({len(y):,} test rows) ---")
        print(f"  RMSE    naive {obs['rmse_naive']:.4f} -> model {obs['rmse_model']:.4f}"
              f"   Δ {bs['rmse']['obs']:+.4f}"
              f"  95% CI [{bs['rmse']['lo']:+.4f}, {bs['rmse']['hi']:+.4f}]"
              f"  P(better)={bs['rmse']['p_better']:.2f}"
              f"  {bs['rmse']['label']}")
        if bs["drug_r"] is not None:
            print(f"  drug_r  naive {obs['drug_r_naive']:.4f} -> model {obs['drug_r_model']:.4f}"
                  f"   Δ {bs['drug_r']['obs']:+.4f}"
                  f"  95% CI [{bs['drug_r']['lo']:+.4f}, {bs['drug_r']['hi']:+.4f}]"
                  f"  P(better)={bs['drug_r']['p_better']:.2f}"
                  f"  {bs['drug_r']['label']}")
        else:
            print(f"  drug_r  model {obs['drug_r_model']:.4f}  ·  naive 는 정의되지 않음 "
                  f"(그룹 내 예측이 상수) → 비교 불가")

    d_rmse = np.array([r[0] for r in rows])
    d_drug = np.array([r[1] for r in rows])
    n = len(files)

    print(f"\n{'=' * 78}")
    print(f"{args.mode} — {n}개 seed 종합 (각 seed는 다른 split + 다른 초기화)")
    print("=" * 78)

    def across(name: str, d: np.ndarray, lower_is_better: bool) -> dict:
        # Seeds where the baseline metric was undefined contribute no delta.
        # Averaging them in produced "+nan, 우세 0/10", which reads as a loss.
        finite = d[np.isfinite(d)]
        if finite.size == 0:
            print(f"  {name:8s} 비교 불가 — 모든 seed 에서 naive 쪽이 정의되지 않았다 "
                  f"(그룹 내 예측이 상수)")
            return {"mean": float("nan"), "sd": float("nan"), "wins": 0, "n": 0,
                    "comparable": False}
        d = finite
        n_eff = d.size
        wins = int(np.sum(d < 0) if lower_is_better else np.sum(d > 0))
        rec = {"mean": float(d.mean()), "sd": float(d.std(ddof=1)) if n_eff > 1 else float("nan"),
               "wins": wins, "n": n_eff, "comparable": True}
        line = (f"  {name:8s} Δ 평균 {d.mean():+.4f}"
                f"  (seed 간 표준편차 {rec['sd']:.4f})"
                f"  모델 우세 {wins}/{n_eff} seed")
        if n_eff > 2:
            t = stats.ttest_1samp(d, 0.0)
            rec["t_p"] = float(t.pvalue)
            line += f"  · 1-표본 t 검정 p={t.pvalue:.3f}"
        print(line)
        return rec

    agg = {"rmse": across("RMSE", d_rmse, True),
           "drug_r": across("drug_r", d_drug, False)}

    sig_rmse = sum(1 for s in per_seed if s["bootstrap"]["rmse"]["significant"])
    sig_drug = sum(1 for s in per_seed
                   if s["bootstrap"].get("drug_r") and s["bootstrap"]["drug_r"]["significant"])
    print(f"\n  seed 내 bootstrap에서 유의: RMSE {sig_rmse}/{n} · drug_r {sig_drug}/{n}")

    # The old rule was `wins >= 80% and within-seed significant >= 50%`, which
    # ignored the across-seed test entirely -- the one thing this project's own
    # design says is decisive, because the seed (a different split AND a
    # different init) is the dominant source of variance. It declared a win at
    # t-test p=0.133. Three levels now, and the across-seed test gates the top
    # one.
    rm = agg["rmse"]
    n_eff = rm.get("n", 0) or 1
    win_frac = rm["wins"] / n_eff
    t_p = rm.get("t_p", float("nan"))
    # Sign test, two-sided, as a distribution-free companion to the t-test.
    from math import comb
    k, sign_p = rm["wins"], float("nan")
    if n_eff:
        tail = sum(comb(n_eff, i) for i in range(max(k, n_eff - k), n_eff + 1)) / 2 ** n_eff
        sign_p = min(1.0, 2 * tail)

    if np.isfinite(t_p) and t_p < 0.05 and win_frac >= 0.7:
        verdict = "유의 — 모델이 floor 를 넘었다고 주장할 수 있다."
    elif win_frac >= 0.7:
        verdict = (f"징후 있으나 불충분 — {rm['wins']}/{n_eff} seed 에서 우세하지만 "
                   f"seed 간 검정이 유의하지 않다 (t p={t_p:.3f}, 부호검정 p={sign_p:.3f}). "
                   f"우위를 주장하지 말 것.")
    elif np.isfinite(t_p) and t_p < 0.05 and win_frac <= 0.3:
        # A significant LOSS is not "no difference". summarize() already names
        # it per seed ("유의하게 열세"), but the across-seed verdict only asked
        # whether the model won, so GDSC1's unseen-drug subset -- 0/10 seeds,
        # t p=0.000, every within-seed CI entirely on the wrong side -- was
        # reported as "차이가 변동 안에 있다". It is well outside that
        # variation, in the other direction, and that is itself a finding:
        # f_theta actively hurts on drugs the training study never screened.
        verdict = ("유의하게 열세 — 모델이 floor보다 나쁘다. "
                   f"{n_eff - rm['wins']}/{n_eff} seed 에서 열세이고 seed 간 검정이 "
                   f"유의하다 (t p={t_p:.3f}, 부호검정 p={sign_p:.3f}).")
    else:
        verdict = "없음 — 차이가 split·초기화 변동 안에 있다."
    print(f"\n  판정: {verdict}")
    print(f"  (근거: 우세 {rm['wins']}/{n_eff} · t p={t_p:.3f} · 부호검정 p={sign_p:.3f} · "
          f"seed 내 유의 {sig_rmse}/{n})")
    if n < 10:
        print(f"  주의: seed {n}개는 적다. 설계안 기준은 10개 이상이다.")

    if args.json:
        args.json.parent.mkdir(parents=True, exist_ok=True)
        args.json.write_text(json.dumps(
            {"mode": args.mode, "n_seeds": n, "n_boot": args.n_boot,
             "per_seed": per_seed, "across_seeds": agg,
             "significant_within_seed": {"rmse": sig_rmse, "drug_r": sig_drug},
             "verdict": verdict}, indent=2, ensure_ascii=False))
        print(f"\nwrote {args.json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
