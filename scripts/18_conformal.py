#!/usr/bin/env python
"""
승부처 3 — 보정된 예측구간과 선택적 예측.

    18_conformal.py --stepc-dir results/stepc_GDSC2_PRISM_LDO --mode LDO \
        --train-data data/processed/GDSC2_PRISM [--alpha 0.1 0.05] [--publish]

WHY THIS, AND WHY NOW. §07 measured two things about f_theta: on drugs the
training study screened it beats its own mean-effects floor and transfers
across studies, and on drugs it has never seen it is *worse* than that floor
(GDSC2 -> GDSC1: per-drug r 0.1335 vs 0.2091, 0/10 seeds, every within-seed
interval on the wrong side). So the remaining contribution is not a larger
interaction term. It is knowing when to switch it off. That is a statement
about calibrated uncertainty, which is what this computes.

THE ONE DECISION THAT MATTERS: the exchangeable unit is the DRUG, not the row.

Split conformal over rows would draw its calibration residuals from rows whose
drug the model has already seen. The guarantee you buy is then about "a new
(cell, drug) pair of a known drug" -- precisely the regime that does not fail.
For a genuinely new drug, exchangeability with the calibration set is broken
and the guarantee is void, however tight the interval looks.

So the held-out set is split BY DRUG: calibration drugs and evaluation drugs
are different unseen drugs. Calibration distribution then matches deployment
distribution, and the finite-sample guarantee is restored for the thing we
actually do -- score a compound the model was never trained on. The unit
follows the split mode, the same rule 08_paired_bootstrap.py uses for its
resampling unit:

    LDO -> drug     LCO -> cell line     LPO -> row

03_train_meanfx.py IS NOT MODIFIED. A dedicated calibration split would mean
editing the most load-bearing script in the project. Instead the held-out set
that 03 already stored (preds_<MODE>_seed*.npz) is halved: both halves are data
the model never trained on, which is all split conformal requires. The training
drug set is recovered by re-deriving the split from the same seed, and the guard
below refuses to continue if that re-derivation disagrees with the stored file.

THREE SCORES, reported side by side.

  abs       |y - yhat|. Constant width. What you would do without thinking,
            and the thing to beat.
  norm      |y - yhat| / sigma(d), sigma from CHEMICAL DISTANCE to the nearest
            training drug. Adaptive: a compound unlike anything in training
            gets a wide interval. sigma is a function of features only, never
            of labels, so it cannot leak.
  mondrian  a separate quantile per distance bin. Group-conditional coverage
            by construction, paid for with a smaller n per bin.

WHAT IS REPORTED, and why marginal coverage alone is not enough.

  coverage      marginal, and CONDITIONAL on distance quintile. A predictor can
                sit at 90% overall while the novel-drug bin is at 60%; that is
                the failure this whole exercise exists to catch.
  width         median, and divided by the label sd (AUC sd ~0.15), because a
                raw width means nothing without the scale.
  risk-coverage abstain on the widest tau of predictions, report RMSE on what
                is retained -- for the model AND for me_only, on the same rows.
                The gate claim is whether the model beats its floor on the
                retained set at some tau while it loses on the whole set.

BASELINES, because a conformal claim needs one like any other. me_only (same
checkpoint, f_theta off) goes through the identical machinery. The second
baseline that belongs here -- an uncalibrated interval built from the model's
own TRAINING residuals, which should visibly under-cover on unseen drugs -- is
NOT implemented: 03_train_meanfx.py stores test predictions only, so those
residuals do not exist on disk. A first attempt faked it by taking a plain
quantile of the same held-out calibration half; that covered at target and
compared nothing, so it was removed rather than left in looking like evidence.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def load_sibling(name: str, stem: str):
    """Import a sibling script by path (module names cannot start with a digit)."""
    path = Path(__file__).resolve().parent / name
    spec = importlib.util.spec_from_file_location(stem, path)
    if spec is None or spec.loader is None:
        sys.exit(f"cannot import {path}")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[stem] = mod
    spec.loader.exec_module(mod)
    return mod


def conformal_q(scores: np.ndarray, alpha: float) -> float:
    """Finite-sample-valid split-conformal quantile.

    The level is ceil((n+1)(1-alpha))/n, not the plain (1-alpha) empirical
    quantile: with n calibration points the plain version under-covers by
    about alpha/n, which matters exactly when n is small -- and n here is a
    number of DRUGS, so it is small.
    Returns inf when n is too small for the level to exist at all
    (n < 1/alpha - 1), which is honest rather than a silently tight interval.
    """
    n = len(scores)
    if n == 0:
        return float("inf")
    k = int(np.ceil((n + 1) * (1.0 - alpha)))
    if k > n:
        return float("inf")
    return float(np.sort(scores)[k - 1])


def group_split(keys: np.ndarray, frac: float, rng: np.random.Generator
                ) -> tuple[np.ndarray, np.ndarray]:
    """Halve rows by GROUP: no group appears on both sides.

    This is the whole point of the file -- see the module docstring. Returns
    boolean masks (calibration, evaluation).
    """
    uniq = np.unique(keys)
    rng.shuffle(uniq)
    n_cal = max(1, int(round(len(uniq) * frac)))
    cal_groups = set(uniq[:n_cal].tolist())
    is_cal = np.fromiter((k in cal_groups for k in keys), bool, len(keys))
    return is_cal, ~is_cal


#: Floor on the distance normaliser, as a fraction of the mean distance.
RIDGE_FRAC = 0.10


def chem_sigma(drug_feat: np.ndarray, train_drugs: np.ndarray,
               held_drugs: np.ndarray, kind: str) -> dict[int, float]:
    """sigma per held-out drug: distance to its NEAREST training drug.

    Uses features only. No label touches this, so normalising the conformity
    score by it does not leak and the coverage guarantee survives.
    """
    A = drug_feat[held_drugs].astype(np.float64)
    B = drug_feat[train_drugs].astype(np.float64)
    if kind == "tanimoto":
        # Binary fingerprints: Tanimoto is the right similarity, and
        # 1 - Tanimoto the matching distance.
        inter = A @ B.T
        a = A.sum(1)[:, None]
        b = B.sum(1)[None, :]
        denom = a + b - inter
        sim = np.divide(inter, denom, out=np.zeros_like(inter), where=denom > 0)
    else:
        An = A / (np.linalg.norm(A, axis=1, keepdims=True) + 1e-12)
        Bn = B / (np.linalg.norm(B, axis=1, keepdims=True) + 1e-12)
        sim = An @ Bn.T
    dist = 1.0 - sim.max(axis=1)
    dist = np.clip(dist, 0.0, None)
    m = float(dist.mean())
    if m <= 1e-12:
        return {int(d): 1.0 for d in held_drugs}
    # A ridge on the normaliser, not a token epsilon. A held-out drug whose
    # nearest training neighbour is (nearly) identical gets dist ~ 0, and a
    # sigma of ~0 makes its conformity score |y-yhat|/sigma explode, which
    # drags the quantile up and over-widens the interval for every other drug.
    # Under LDO the same drug cannot be on both sides, but a merged dataset
    # carries near-duplicates (salt forms, isomers), so the floor has to be a
    # real fraction of the typical distance. Still a function of features
    # alone -- no label enters, so the coverage guarantee is untouched.
    ridge = RIDGE_FRAC * m
    scale = (dist + ridge) / (m + ridge)
    return {int(d): float(s) for d, s in zip(held_drugs, scale)}


def ensemble_sd(bag: dict, cell, drug, own, min_others: int):
    """seed 앙상블 불일치, LEAVE-ONE-SEED-OUT.

    각 seed 는 다른 split 이므로 한 쌍은 일부 seed 의 테스트 집합에만 들어간다
    (test_frac 0.2 면 약 20%). 그 쌍에 대한 불일치는 **다른** seed 들의 예측만으로
    계산해야 한다. 채점 대상 seed 의 예측을 포함하면 정규화 항이 평가 중인 예측
    자체의 함수가 되어 누출이고, 신호를 실제보다 좋게 보이게 만든다.

    20_nonconformity.py 가 이 함수를 그대로 쓴다 — 같은 규칙을 두 곳에 적으면
    한 곳을 잊는다(§05-2).

    :returns: 사용 불가한 행은 nan
    """
    out = np.full(len(cell), np.nan)
    for i, (c, d, m) in enumerate(zip(cell, drug, own)):
        arr = bag.get((int(c), int(d)))
        if arr is None or len(arr) - 1 < min_others:
            continue
        a = np.asarray(arr, float)
        n = len(a) - 1
        tot = a.sum() - float(m)
        sq = (a ** 2).sum() - float(m) ** 2
        out[i] = np.sqrt(max(sq / n - (tot / n) ** 2, 0.0))
    return out


def under_root(q, root: Path):
    """상대 경로를 $DRP_ROOT 기준으로 푼다.

    jobd 는 자기 git clone 디렉터리에서 작업을 실행하므로 큐에 적은
    `results/...` 같은 상대 경로가 거기서 풀린다. 대화형으로 `cd ~/drp` 뒤에
    돌릴 때는 맞고 큐에서는 틀리는, 전형적으로 조용한 차이다 — nz-04 가
    "manifest 없음: data/processed/GDSC2_nz/manifest.json" 으로 2초에 죽었다.
    job 파일마다 절대 경로를 적게 하는 대신 스크립트가 책임진다.
    """
    if q is None:
        return None
    q = Path(q).expanduser()
    return q if q.is_absolute() else (root / q)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--stepc-dir", type=Path, required=True)
    ap.add_argument("--train-data", type=Path, required=True)
    ap.add_argument("--mode", default="LDO", choices=["LPO", "LCO", "LDO"])
    ap.add_argument("--alpha", type=float, nargs="+", default=[0.1, 0.05])
    ap.add_argument("--cal-frac", type=float, default=0.5)
    ap.add_argument("--bins", type=int, default=5, help="distance bins (mondrian, conditional coverage)")
    ap.add_argument("--distance", default="auto", choices=["auto", "cosine", "tanimoto"])
    # 20_nonconformity.py 에서 측정한 결과: 화학적 거리는 |잔차| 와 Spearman
    # -0.0055 로 사실상 무신호이고 부호도 거꾸로다(약물 대부분이 학습 집합에
    # 거의 동일한 구조를 갖는다). 앙상블 불일치는 +0.0707 로 약하지만 다섯
    # 분위에서 단조 상승한다. 기본값을 그쪽으로 둔다.
    ap.add_argument("--sigma", default="ensemble", choices=["ensemble", "distance"],
                    help="비적합도 정규화에 쓸 신호 (기본: 앙상블 불일치)")
    ap.add_argument("--min-other-seeds", type=int, default=3)
    ap.add_argument("--naive-from", type=Path, default=None,
                    help="24_trainpreds.py 가 만든 trainpreds_*.npz 디렉터리. "
                         "주면 보정 없는 비교군(no_calib) 행을 추가한다")
    ap.add_argument("--max-seeds", type=int, default=0)
    ap.add_argument("--csv", type=Path)
    ap.add_argument("--publish", action="store_true")
    args = ap.parse_args()

    root = Path(os.environ.get("DRP_ROOT", str(Path.home() / "drp")))
    args.stepc_dir = under_root(args.stepc_dir, root)
    args.train_data = under_root(args.train_data, root)
    args.csv = under_root(args.csv, root)
    m03 = load_sibling("03_train_meanfx.py", "meanfx")

    man_p = (args.train_data / "manifest.json").expanduser()
    man = json.loads(man_p.read_text()) if man_p.is_file() else {}
    ds = m03.load_real(args.train_data / "pairs.parquet",
                       args.train_data / "cell_feat.npz",
                       args.train_data / "drug_feat.npz", "auc")
    label_sd = float(ds.y.std())
    print(f"입력     : {man.get('out_name', args.train_data.name)}  "
          f"{len(ds.y):,} 쌍 · 약물 {ds.drug_feat.shape[0]} · 라벨 sd {label_sd:.4f}")

    kind = args.distance
    if kind == "auto":
        uniq = np.unique(ds.drug_feat[: min(64, len(ds.drug_feat))])
        kind = "tanimoto" if np.all(np.isin(uniq, (0.0, 1.0))) else "cosine"
    print(f"거리     : {kind}  ({man.get('drug_features', '?')})")

    ckpts = sorted(args.stepc_dir.glob(f"preds_{args.mode}_seed*.npz"),
                   key=lambda p: int(p.stem.split("seed")[-1]))
    if args.max_seeds:
        ckpts = ckpts[: args.max_seeds]
    if not ckpts:
        sys.exit(f"preds_{args.mode}_seed*.npz 없음: {args.stepc_dir}")
    print(f"seed     : {len(ckpts)}개")

    cfg_p = args.stepc_dir / f"meanfx_{args.mode}_seed0.json"
    cfg = json.loads(cfg_p.read_text())["config"] if cfg_p.is_file() else {}
    scaffold = bool(cfg.get("scaffold_ldo", False))
    print(f"sigma    : {args.sigma}")
    print(f"split    : {args.mode}  scaffold={scaffold}  "
          f"보정 비율 {args.cal_frac:.0%} ({'약물' if args.mode == 'LDO' else '세포주' if args.mode == 'LCO' else '행'} 단위)")
    print()

    # The split key, built once: 03 uses the drug axis, or scaffold ids mapped
    # onto it for a --scaffold-ldo run.
    split_key = ds.drug
    if args.mode == "LDO" and scaffold:
        if ds.smiles is None:
            print("  [warn] scaffold 실행인데 npz 에 SMILES 가 없다 — 약물 단위로 간다",
                  file=sys.stderr)
        else:
            groups = m03.scaffold_groups(ds.smiles)
            split_key = groups[ds.drug]
            print(f"split key : scaffold {len(set(groups.tolist()))}개 "
                  f"(약물 {ds.drug_feat.shape[0]}개)")

    # 앙상블 불일치는 seed 를 가로질러 모은 예측이 필요하다. cell/drug 코드는
    # 같은 npz 순서에서 오므로 seed 간에 비교 가능하다.
    bag: dict = {}
    if args.sigma == "ensemble":
        from collections import defaultdict as _dd
        bag = _dd(list)
        for f_ in ckpts:
            z_ = np.load(args.stepc_dir / f"preds_{args.mode}_seed"
                         f"{f_.stem.split('seed')[-1]}.npz", allow_pickle=True)
            for c_, d_, m_ in zip(z_["cell"], z_["drug"], z_["model"]):
                bag[(int(c_), int(d_))].append(float(m_))
        n_ok = sum(1 for v in bag.values() if len(v) - 1 >= args.min_other_seeds)
        print(f"앙상블   : 쌍 {len(bag):,}개 중 다른 seed {args.min_other_seeds}개 "
              f"이상에서 관측된 쌍 {n_ok:,}개")

    rows: list[dict] = []
    cond_rows: list[dict] = []
    rc_rows: list[dict] = []

    for f in ckpts:
        seed = int(f.stem.split("seed")[-1])
        z = np.load(f, allow_pickle=True)
        y, me_only, model = z["y"].astype(float), z["naive"].astype(float), z["model"].astype(float)
        cell, drug = z["cell"], z["drug"]

        # --- guard: the re-derived split must agree with the stored file ----
        # If it does not, the training drug set is wrong and every distance,
        # every sigma and every quantile below is wrong with it -- silently.
        # Rebuild the split key exactly as 03 does (03_train_meanfx.py:393-402):
        # make_split takes no scaffold argument -- main() remaps the drug axis
        # to scaffold ids and passes THAT as the split key. Replicating the
        # remap here is what makes the re-derivation match; the guard below
        # still has the final word.
        tr, va, te = m03.make_split(ds.cell, split_key, args.mode, seed)
        if len(te) != len(y) or set(np.unique(ds.drug[te]).tolist()) != set(np.unique(drug).tolist()):  # noqa: E501
            sys.exit(f"seed {seed}: split 재유도가 저장된 예측과 다르다 "
                     f"(재유도 test {len(te):,}행/약물 {len(np.unique(ds.drug[te]))}, "
                     f"저장 {len(y):,}행/약물 {len(np.unique(drug))}). "
                     f"03_train_meanfx.py 의 make_split 이나 입력이 바뀌었다면 "
                     f"이 스크립트를 맞춰야 한다.")
        train_drugs = np.unique(ds.drug[tr])
        held_drugs = np.unique(drug)

        # --- 보정 없는 비교군용 학습 행 잔차 (--naive-from) -----------------
        tr_resid = None
        if args.naive_from is not None:
            tf = under_root(args.naive_from, root) / f"trainpreds_{args.mode}_seed{seed}.npz"
            if not tf.exists():
                sys.exit(f"없음: {tf}  (24_trainpreds.py 를 먼저 돌린다)")
            tz = np.load(tf)
            if len(tz["y"]) != len(tr):
                sys.exit(f"seed {seed}: trainpreds 행 {len(tz['y']):,} vs 재유도 학습 행 "
                         f"{len(tr):,} — 같은 실행이 아니다")
            tr_resid = {"model": np.abs(tz["y"].astype(float) - tz["model"].astype(float)),
                        "me_only": np.abs(tz["y"].astype(float) - tz["naive"].astype(float))}

        # --- calibration / evaluation halves, group-disjoint ----------------
        # Group by the unit the split itself used: scaffold for a scaffold LDO
        # run, otherwise drug. Two drugs sharing a scaffold were assigned to the
        # same side together, so treating them as independent calibration
        # points would inflate n and tighten the quantile on a false count.
        keys = (split_key[te] if args.mode == "LDO"
                else cell if args.mode == "LCO" else np.arange(len(y)))
        rng = np.random.default_rng(1000 + seed)
        is_cal, is_ev = group_split(keys, args.cal_frac, rng)

        if args.sigma == "distance":
            sig_map = chem_sigma(ds.drug_feat, train_drugs, held_drugs, kind)
            sigma = np.array([sig_map[int(d)] for d in drug])
            usable = np.ones(len(y), bool)
        else:
            raw = ensemble_sd(bag, cell, drug, model, args.min_other_seeds)
            usable = np.isfinite(raw)
            if usable.sum() < 200:
                print(f"  [skip] seed {seed}: 앙상블 불일치를 계산할 수 있는 행이 "
                      f"{int(usable.sum())}개뿐이다", file=sys.stderr)
                continue
            # 평균 1 로 맞추고 0 에서 떨어뜨린다 — chem_sigma 와 같은 규칙.
            m_ = float(raw[usable].mean())
            sigma = np.where(usable, (raw + RIDGE_FRAC * m_) / (m_ * (1 + RIDGE_FRAC)), 1.0)

        # 신호를 계산할 수 없는 행은 양쪽에서 제외한다 — 보정에 넣으면 1.0 이라는
        # 가짜 sigma 가 분위수를 오염시키고, 평가에 넣으면 커버리지가 그 가짜
        # 값으로 측정된다.
        is_cal &= usable
        is_ev &= usable

        for which, pred in (("model", model), ("me_only", me_only)):
            resid = np.abs(y - pred)
            # bins from sigma, which is label-free, so the same bins apply to
            # calibration and evaluation without leaking.
            edges = np.quantile(sigma, np.linspace(0, 1, args.bins + 1))
            edges[0], edges[-1] = -np.inf, np.inf
            b = np.digitize(sigma, edges[1:-1])

            for alpha in args.alpha:
                q_abs = conformal_q(resid[is_cal], alpha)
                q_nrm = conformal_q((resid / sigma)[is_cal], alpha)
                w_abs = np.full(is_ev.sum(), 2.0 * q_abs)
                w_nrm = 2.0 * q_nrm * sigma[is_ev]
                # Mondrian: one quantile per bin, so a bin that is hard gets
                # its own width instead of borrowing the easy bins'.
                q_mon = {k: conformal_q((resid)[is_cal & (b == k)], alpha)
                         for k in range(args.bins)}
                w_mon = 2.0 * np.array([q_mon[int(k)] for k in b[is_ev]])
                # 보정 없는 비교군. held-out 보정 집합이 없을 때 사람이
                # 실제로 쥐는 것: 모델 자신의 "학습 행" 잔차에서 뽑은 평범한
                # (1-alpha) 경험분위수. 1차 시도는 같은 held-out 보정 절반에서
                # 뽑아서 당연히 목표를 맞췄고 아무것도 비교하지 못했다 —
                # 그래서 제거했다가, 24_trainpreds.py 로 학습 행 예측을
                # 복원해 제대로 되살렸다. 학습 행은 모델이 맞춘 행이므로
                # 잔차가 작고, 미지 약물에서 미달해야 한다. 그 미달이
                # "정직한 구간은 held-out 보정으로 만들어야 한다"의 증거다.
                extra = []
                if tr_resid is not None and which in tr_resid:
                    q_tr = float(np.quantile(tr_resid[which], 1.0 - alpha))
                    extra.append(("no_calib", q_tr,
                                  np.full(int(is_ev.sum()), 2.0 * q_tr)))
                for score, half, width in [("abs", q_abs, w_abs),
                                           ("norm", q_nrm, w_nrm),
                                           ("mondrian", None, w_mon)] + extra:
                    cov = float(np.mean(resid[is_ev] <= width / 2.0))
                    rows.append({
                        "seed": seed, "which": which, "alpha": alpha, "score": score,
                        "coverage": cov, "target": 1.0 - alpha,
                        "width_med": float(np.median(width)),
                        "width_over_sd": float(np.median(width) / label_sd),
                        "n_cal_groups": int(len(np.unique(keys[is_cal]))),
                        "n_ev": int(is_ev.sum()),
                    })
                    if score == "norm":
                        for k in range(args.bins):
                            sel = is_ev & (b == k)
                            if sel.sum() < 20:
                                continue
                            cond_rows.append({
                                "seed": seed, "which": which, "alpha": alpha, "bin": k,
                                "sigma_med": float(np.median(sigma[sel])),
                                "coverage": float(np.mean(
                                    resid[sel] <= (q_nrm * sigma[sel]))),
                                "n": int(sel.sum()),
                            })

            # --- risk-coverage: abstain on the widest, keep the rest --------
            # Ordering comes from sigma, so both model and me_only abstain on
            # exactly the same rows and the comparison stays paired.
            order = np.argsort(sigma[is_ev], kind="stable")
            yv, pv = y[is_ev][order], pred[is_ev][order]
            for tau in (0.0, 0.1, 0.2, 0.3, 0.5):
                keep = int(round(len(yv) * (1.0 - tau)))
                if keep < 50:
                    continue
                rc_rows.append({
                    "seed": seed, "which": which, "abstain": tau,
                    "rmse": float(np.sqrt(np.mean((pv[:keep] - yv[:keep]) ** 2))),
                    "n": keep,
                })

    # 모든 seed 가 건너뛰어지면(예: --max-seeds 3 --sigma ensemble 은 앙상블
    # 불일치를 낼 다른 seed 가 모자라 전부 [skip]) rows 가 비어 열이 없는
    # DataFrame 이 되고, 아래 tab.which 에서 AttributeError 로 죽었다. 그 대신
    # 이유를 말하고 0 이 아닌 코드로 끝낸다 -- 빈 표를 성공으로 내지 않는다.
    if not rows:
        sys.exit(f"평가된 seed 가 없다 ({len(ckpts)} 개 전부 건너뜀). "
                 f"--sigma {args.sigma} 는 seed 마다 다른 seed {args.min_other_seeds}개 "
                 f"이상의 예측이 필요하다 -- --max-seeds 를 늘리거나 --sigma 를 바꿔라.")
    tab = pd.DataFrame(rows)
    cond = pd.DataFrame(cond_rows)
    rc = pd.DataFrame(rc_rows)
    if args.csv:
        args.csv.parent.mkdir(parents=True, exist_ok=True)
        tab.to_csv(args.csv, index=False)
        cond.to_csv(args.csv.with_name(args.csv.stem + "_cond.csv"), index=False)
        rc.to_csv(args.csv.with_name(args.csv.stem + "_rc.csv"), index=False)
        print(f"wrote {args.csv} (+ _cond, _rc)")

    lines: list[str] = []

    def emit(s: str = "") -> None:
        lines.append(s)
        print(s)

    emit("=" * 78)
    emit(f"보정된 예측구간 — {man.get('out_name', args.train_data.name)} / {args.mode} / "
         f"{len(ckpts)} seed · sigma={args.sigma}")
    emit("=" * 78)
    for alpha in args.alpha:
        emit()
        emit(f"--- 목표 커버리지 {1 - alpha:.0%} ---")
        emit(f"  {'':9s} {'score':10s} {'커버리지':>10s} {'구간폭':>9s} {'폭/라벨sd':>10s} {'보정 그룹':>9s}")
        for which in ("model", "me_only"):
            for score in ("abs", "norm", "mondrian", "no_calib"):
                sub = tab[(tab.which == which) & (tab.alpha == alpha) & (tab.score == score)]
                if sub.empty:
                    continue
                emit(f"  {which:9s} {score:10s} {sub.coverage.mean():10.3f} "
                     f"{sub.width_med.mean():9.4f} {sub.width_over_sd.mean():10.2f} "
                     f"{sub.n_cal_groups.mean():9.0f}")
        if not tab[tab.score == "no_calib"].empty:
            emit("  no_calib = 모델의 학습 행 잔차로 만든 구간. held-out 보정 집합이")
            emit("  없을 때 사람이 실제로 쥐는 것이고, 목표에 미달해야 정상이다 —")
            emit("  그 미달이 held-out 보정이 필요한 이유의 증거다.")
        else:
            emit("  보정 없는 비교군(no_calib)은 --naive-from 을 주면 나온다")
            emit("  (24_trainpreds.py 로 학습 행 예측을 먼저 복원한다).")

    if not cond.empty:
        emit()
        emit("--- 조건부 커버리지 (norm, 화학적 거리 분위) ---")
        emit("  주변 커버리지가 목표를 맞춰도 가장 낯선 약물 구간이 무너질 수 있다.")
        for alpha in args.alpha:
            for which in ("model", "me_only"):
                sub = cond[(cond.alpha == alpha) & (cond.which == which)]
                if sub.empty:
                    continue
                g = sub.groupby("bin").agg(cov=("coverage", "mean"),
                                           sig=("sigma_med", "mean"),
                                           n=("n", "mean")).reset_index()
                cells = " ".join(f"bin{int(r.bin)} {r.cov:.3f}" for r in g.itertuples())
                emit(f"  α={alpha:.2f} {which:9s} {cells}")

    if not rc.empty:
        emit()
        emit("--- risk-coverage: 낯선 쪽을 버리면 model 이 floor 를 넘는가 ---")
        emit(f"  {'보류':>6s} {'model RMSE':>12s} {'me_only RMSE':>14s} {'Δ':>9s} {'남은 n':>10s}")
        for tau in sorted(rc.abstain.unique()):
            a = rc[(rc.abstain == tau) & (rc.which == "model")]
            b_ = rc[(rc.abstain == tau) & (rc.which == "me_only")]
            if a.empty or b_.empty:
                continue
            d = a.rmse.mean() - b_.rmse.mean()
            emit(f"  {tau:6.0%} {a.rmse.mean():12.4f} {b_.rmse.mean():14.4f} "
                 f"{d:+9.4f} {a.n.mean():10.0f}")
        emit("  Δ 가 음수여야 model 이 우세다. 전체(보류 0%)에서 지고 보류를 늘리며")
        emit("  부호가 바뀌면, 그것이 '모델이 자기가 쓸모있는 구간을 안다'는 뜻이다.")
        emit("  부호가 안 바뀌면 게이트로 쓸 신호가 화학적 거리에는 없다는 뜻이고,")
        emit("  그것도 보고할 결과다.")

    emit()
    emit("판정 전에: 이 표의 수치는 seed 평균이다. 주장하려면 08_paired_bootstrap.py")
    emit("와 같은 방식으로 seed 간 검정을 거쳐야 한다 — 커버리지는 목표와의 차이에,")
    emit("폭과 RMSE 는 model 대 me_only 의 쌍 차이에 대해.")

    if args.publish:
        ctl = Path(os.environ.get("DRP_CONTROL", str(root / "control")))
        if (ctl / ".git").is_dir():
            (ctl / "results").mkdir(parents=True, exist_ok=True)
            name = f"{man.get('out_name', args.train_data.name)}_{args.mode}"
            md = ctl / "results" / f"conformal_{name}.md"
            md.write_text(
                f"# 보정된 예측구간 — {name}\n\n_generated by 18_conformal.py_\n\n"
                "교환가능 단위는 약물이다. held-out 집합을 약물 단위로 쪼개 보정 약물과\n"
                "평가 약물을 서로 다른 미지 약물로 두었다 — 그래야 보정 분포가 배치\n"
                "분포와 일치하고 유한표본 보증이 성립한다.\n\n"
                "```\n" + "\n".join(lines) + "\n```\n", encoding="utf-8")
            print(f"\npublished: {md}")
        else:
            print(f"\n[warn] control repo 없음: {ctl}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
