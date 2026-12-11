#!/usr/bin/env python
"""
비적합도 신호가 오차를 예측하는가 — conformal 에 끼워 넣기 전에 먼저 잰다.

    20_nonconformity.py --stepc-dir results/stepc_GDSC2_PRISM_LDO \
        --train-data data/processed/GDSC2_PRISM --mode LDO

WHY THIS COMES FIRST. 18_conformal.py normalised its conformity score by the
chemical distance to the nearest training drug, on the reasoning that a
structurally novel compound deserves a wider interval. Measured on two
datasets, that was wrong in a specific way: the bin CLOSEST to training
under-covered (0.771 / 0.767 against a 0.90 target) while the most novel bin
over-covered, and the normalised score produced WIDER median intervals than the
plain one. Distance does not predict error magnitude.

That cost two full runs to discover, because the apparatus was built before the
signal was checked. So this file does only one thing: for each candidate signal
it reports how well the signal ranks the absolute residual. A signal that
cannot rank error has no business widening an interval, and one number settles
it before any conformal machinery is written.

Candidates:
  chem_dist   distance to the nearest training drug (what 18 used)
  ens_sd      disagreement across the seed ensemble -- LEAVE-ONE-SEED-OUT
  n_seen      how many seeds held this drug out at all (a crude proxy)

THE LEAK TO AVOID. Each seed is a different split, so a pair is in the test set
of only some seeds (~20% with test_frac 0.2; ~6 of 30). Ensemble disagreement
for a pair must be computed from the OTHER seeds' predictions only. Including
the seed whose residual is being scored makes the normaliser a function of the
very prediction under evaluation, which both leaks and flatters the signal.

TWO DIFFERENT TARGETS, and conflating them is what the first pass got wrong.

  |resid|     how big the model's error is. A signal that ranks this can widen
              an interval honestly. ens_sd does (Spearman +0.0707, monotone).
  advantage   |resid_floor| - |resid_model|, i.e. how much f_theta HELPS on this
              row. A GATE needs this one, not the first. Measured: abstaining on
              high ens_sd flipped the model from -0.0023 to +0.0024 against its
              floor, because high disagreement marks rows where f_theta is doing
              something -- and those are rows where it helps. Ranking error and
              ranking usefulness are different questions, and ens_sd answers
              only the first.

So each signal is scored against BOTH. `snr` (|f_theta| / ens_sd) is in the list
because it is the obvious candidate for the second: it asks whether the
interaction term moves the prediction by more than the ensemble's own noise.

Reported per signal and target: Spearman, and the target's mean by signal
quintile. A usable signal is monotone with the right sign. Distance came out
NEGATIVE against |resid|, which is why wider-for-novel made coverage worse.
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


def quintile_profile(sig: np.ndarray, err: np.ndarray, bins: int = 5) -> list[tuple]:
    edges = np.quantile(sig, np.linspace(0, 1, bins + 1))
    edges[0], edges[-1] = -np.inf, np.inf
    b = np.digitize(sig, edges[1:-1])
    out = []
    for k in range(bins):
        m = b == k
        if m.sum() < 20:
            continue
        out.append((k, float(np.median(sig[m])), float(np.mean(err[m])), int(m.sum())))
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--stepc-dir", required=True)
    ap.add_argument("--train-data", required=True)
    ap.add_argument("--mode", default="LDO", choices=["LPO", "LCO", "LDO"])
    ap.add_argument("--target", default="both", choices=["error", "advantage", "both"],
                    help="신호를 무엇에 대해 평가할지 (기본: 둘 다)")
    ap.add_argument("--min-other-seeds", type=int, default=3,
                    help="pairs seen by fewer other seeds are excluded from ens_sd")
    ap.add_argument("--csv")
    args = ap.parse_args()

    root = Path(os.environ.get("DRP_ROOT", str(Path.home() / "drp")))
    args.stepc_dir = under_root(args.stepc_dir, root)
    args.train_data = under_root(args.train_data, root)
    args.csv = under_root(args.csv, root)

    m03 = load_sibling("03_train_meanfx.py", "meanfx")
    m18 = load_sibling("18_conformal.py", "conf")

    man = json.loads((args.train_data / "manifest.json").read_text())
    ds = m03.load_real(args.train_data / "pairs.parquet",
                       args.train_data / "cell_feat.npz",
                       args.train_data / "drug_feat.npz", "auc")
    print(f"입력   : {man.get('out_name', args.train_data.name)} · 약물 "
          f"{ds.drug_feat.shape[0]} · 라벨 sd {ds.y.std():.4f}")

    files = sorted(args.stepc_dir.glob(f"preds_{args.mode}_seed*.npz"),
                   key=lambda p: int(p.stem.split("seed")[-1]))
    if not files:
        sys.exit(f"preds_{args.mode}_seed*.npz 없음: {args.stepc_dir}")
    print(f"seed   : {len(files)}개")

    # 쌍별로 seed 를 가로질러 모은다. cell/drug 코드는 같은 npz 순서에서 오므로
    # seed 간에 비교 가능하다.
    per_seed = []
    bag: dict[tuple[int, int], list[float]] = defaultdict(list)
    for f in files:
        z = np.load(f, allow_pickle=True)
        rec = {k: z[k] for k in ("y", "naive", "model", "cell", "drug")}
        per_seed.append(rec)
        for c, d, m in zip(rec["cell"], rec["drug"], rec["model"]):
            bag[(int(c), int(d))].append(float(m))

    kind = "tanimoto" if np.all(np.isin(
        np.unique(ds.drug_feat[: min(64, len(ds.drug_feat))]), (0.0, 1.0))) else "cosine"
    print(f"거리   : {kind}")

    rows_sig: dict[str, list[np.ndarray]] = defaultdict(list)
    rows_err: list[np.ndarray] = []
    rows_adv: list[np.ndarray] = []
    kept = tot = 0

    for si, (f, rec) in enumerate(zip(files, per_seed)):
        seed = int(f.stem.split("seed")[-1])
        y, mod, cell, drug = rec["y"], rec["model"], rec["cell"], rec["drug"]
        nai = rec["naive"]
        err = np.abs(y - mod).astype(float)
        # 게이트의 목표: f_theta 가 이 행에서 얼마나 도움이 됐나 (양수 = 도움)
        adv = (np.abs(y - nai) - np.abs(y - mod)).astype(float)
        ftheta = np.abs(mod - nai).astype(float)
        tot += len(y)

        # leave-one-seed-out 불일치. 구현은 18_conformal.py 에 하나만 둔다 —
        # 같은 규칙을 두 곳에 적으면 한 곳을 잊는다(§05-2).
        ens = m18.ensemble_sd(bag, cell, drug, mod, args.min_other_seeds)

        tr, _va, te = m03.make_split(ds.cell, ds.drug, args.mode, seed)
        train_drugs = np.unique(ds.drug[tr])
        sig_map = m18.chem_sigma(ds.drug_feat, train_drugs, np.unique(drug), kind)
        chem = np.array([sig_map[int(d)] for d in drug])
        n_seen = np.array([len(bag[(int(c), int(d))]) for c, d in zip(cell, drug)], float)

        ok = np.isfinite(ens)
        kept += int(ok.sum())
        rows_err.append(err[ok])
        rows_adv.append(adv[ok])
        rows_sig["chem_dist"].append(chem[ok])
        rows_sig["ens_sd"].append(ens[ok])
        rows_sig["n_seen"].append(n_seen[ok])
        rows_sig["abs_ftheta"].append(ftheta[ok])
        # 신호대잡음: 상호작용 항이 앙상블 자신의 노이즈보다 크게 움직였나
        with np.errstate(divide="ignore", invalid="ignore"):
            snr = np.where(ens[ok] > 1e-12, ftheta[ok] / ens[ok], 0.0)
        rows_sig["snr"].append(snr)

    err = np.concatenate(rows_err)
    adv = np.concatenate(rows_adv)
    print(f"사용    : {kept:,}/{tot:,} 행 (다른 seed {args.min_other_seeds}개 이상에서 "
          f"관측된 쌍만)")
    if len(err) < 500:
        sys.exit("표본이 너무 적다 — --min-other-seeds 를 낮추거나 seed 를 늘려라")
    print(f"|잔차|  평균 {err.mean():.4f} · 중앙값 {np.median(err):.4f}")
    print(f"advantage 평균 {adv.mean():+.4f} (양수 = f_theta 가 floor 보다 나음)")

    targets = []
    if args.target in ("error", "both"):
        targets.append(("|잔차|", err, "크게 나올 신호를 찾는다 → 구간을 넓힌다"))
    if args.target in ("advantage", "both"):
        targets.append(("advantage", adv, "클 때 f_theta 를 켠다 → 게이트"))

    out = {}
    for tname, tvec, tnote in targets:
        print()
        print("=" * 78)
        print(f"목표: {tname}   ({tnote})")
        print("=" * 78)
        for name in ("chem_dist", "ens_sd", "n_seen", "abs_ftheta", "snr"):
            sig = np.concatenate(rows_sig[name])
            rho = stats.spearmanr(sig, tvec).statistic
            prof = quintile_profile(sig, tvec)
            print()
            print(f"--- {name} ---  Spearman vs {tname} = {rho:+.4f}")
            print(f"  {'분위':>4s} {'신호 중앙값':>12s} {tname+' 평균':>14s} {'n':>10s}")
            for k, sm, em, n in prof:
                print(f"  {k:4d} {sm:12.4f} {em:14.4f} {n:10,}")
            if prof:
                lo, hi = prof[0][2], prof[-1][2]
                print(f"  최저 → 최고 분위: {lo:+.4f} → {hi:+.4f}  "
                      f"({'단조 상승' if hi > lo else '역방향'})")
            out[f"{tname}:{name}"] = {
                "spearman": float(rho),
                "q_profile": [{"bin": k, "sig": sm, "target": em, "n": n}
                              for k, sm, em, n in prof]}
    print()
    print("읽는 법: |잔차| 쪽에서 단조 상승하는 신호만 구간 폭을 조절할 자격이")
    print("있다. 게이트는 advantage 쪽이고, 둘은 다른 질문이다 — ens_sd 는 오차를")
    print("예측하지만 f_theta 가 도움이 되는 곳도 함께 가리켜, 그 행을 버리면")
    print("모델의 우위까지 버린다. 게이트로 쓸 신호는 advantage 쪽에서 골라야 한다.")

    if args.csv:
        Path(args.csv).parent.mkdir(parents=True, exist_ok=True)
        Path(args.csv).write_text(json.dumps(out, indent=2, ensure_ascii=False),
                                  encoding="utf-8")
        print(f"\nwrote {args.csv}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
