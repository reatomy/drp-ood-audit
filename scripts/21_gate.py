#!/usr/bin/env python
"""
조건부 상호작용 항 — g = 1[ens_sd > tau] 로 f_theta 를 켜고 끈다.

    21_gate.py --stepc-dir results/stepc_GDSC2_PRISM_LDO \
        --train-data data/processed/GDSC2_PRISM --mode LDO [--publish]

    ŷ = mu + a_c + b_d + g · f_theta

WHY THE GATE RUNS THIS WAY ROUND. The premise of 승부처 3 was "abstain where the
model is unsure". 20_nonconformity.py measured it and the premise was backwards.
Scored against `advantage` (|resid_floor| - |resid_model|, positive = f_theta
helps), ensemble disagreement is monotone across five quintiles of 622k rows:

    ens_sd 분위    0        1        2        3        4
    advantage   -0.0021  -0.0026  -0.0021  -0.0011  +0.0126

f_theta LOSES to its own floor on the bottom four fifths and wins only on the
top fifth. So the useful gate switches the interaction term ON where the
ensemble disagrees and OFF everywhere else -- the opposite of abstention. It
also explains why abstaining on high ens_sd flipped the model from -0.0023 to
+0.0024 in 18_conformal.py's risk-coverage: that discarded the only rows where
f_theta was earning its place.

TWO THINGS THIS FILE IS CAREFUL ABOUT.

 1. tau is chosen on the CALIBRATION half and applied to the EVALUATION half,
    and the halves are split BY DRUG (by scaffold for a scaffold LDO run), the
    same unit 18_conformal.py uses. Picking a threshold on the rows you then
    score is how a gate flatters itself.
 2. ens_sd is LEAVE-ONE-SEED-OUT (the shared implementation in 18_conformal.py).
    Including the scored seed's own prediction makes the gate a function of the
    prediction it is gating.

OUTPUT. Three predictors on the same evaluation rows -- floor (f_theta off),
ungated model, gated model -- and npz dumps shaped for 08_paired_bootstrap.py
so the two comparisons that matter get a drug cluster bootstrap without any
change to 08:

    gate_vs_floor    naive=floor,         model=gated
    gate_vs_ungated  naive=ungated model, model=gated

The prediction written down before running: the gate will NOT beat the floor
significantly (the effect size above is too small for that), but it SHOULD beat
the ungated model. If the second holds, the claim is structural -- the
interaction term belongs behind a condition, not in every prediction.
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


def pick_tau(raw, y, floor, ft, mask, quantiles):
    """mask 안에서만 tau 를 고른다. 반환 (tau, 분위)."""
    best = None
    for q in quantiles:
        t = float(np.quantile(raw[mask], q))
        g = (raw > t).astype(float)
        e = rmse(y[mask], floor[mask] + g[mask] * ft[mask])
        if best is None or e < best[1]:
            best = (t, e, q)
    return best[0], best[2]


def group_kfold(keys, k: int, rng):
    """그룹 단위 K 폴드. 같은 그룹은 한 폴드에만 들어간다 —
    갈리면 tau 가 평가 행을 간접적으로 보게 된다."""
    lv = np.unique(keys)
    rng.shuffle(lv)
    assign = {g: i % k for i, g in enumerate(lv.tolist())}
    fold = np.array([assign[g] for g in keys])
    return [(fold != i, fold == i) for i in range(k)]


def rmse(y, p):
    return float(np.sqrt(np.mean((np.asarray(p, float) - np.asarray(y, float)) ** 2)))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--stepc-dir", required=True)
    ap.add_argument("--train-data", required=True)
    ap.add_argument("--mode", default="LDO", choices=["LPO", "LCO", "LDO"])
    ap.add_argument("--cal-frac", type=float, default=0.5)
    ap.add_argument("--min-other-seeds", type=int, default=3)
    ap.add_argument("--quantiles", type=float, nargs="+",
                    default=[0.5, 0.6, 0.7, 0.8, 0.9],
                    help="보정 절반에서 탐색할 tau 후보 (ens_sd 분위)")
    ap.add_argument("--dump-root", default="results")
    ap.add_argument("--min-n", type=int, default=5)
    ap.add_argument("--nested", type=int, default=0, metavar="K",
                    help="K>1 이면 중첩 교차검증을 추가로 돈다 (약물/scaffold 단위 "
                         "K 폴드). 기존 절반 분할 결과를 대체하지 않고 함께 낸다")
    ap.add_argument("--publish", action="store_true")
    args = ap.parse_args()

    root = Path(os.environ.get("DRP_ROOT", str(Path.home() / "drp")))
    args.stepc_dir = under_root(args.stepc_dir, root)
    args.train_data = under_root(args.train_data, root)
    args.dump_root = under_root(args.dump_root, root)

    m03 = load_sibling("03_train_meanfx.py", "meanfx")
    m18 = load_sibling("18_conformal.py", "conf")
    m16 = load_sibling("16_crossstudy_report.py", "xs16")

    man = json.loads((args.train_data / "manifest.json").read_text())
    out_name = man.get("out_name") or man["dataset"]
    ds = m03.load_real(args.train_data / "pairs.parquet",
                       args.train_data / "cell_feat.npz",
                       args.train_data / "drug_feat.npz", "auc")
    files = sorted(args.stepc_dir.glob(f"preds_{args.mode}_seed*.npz"),
                   key=lambda p: int(p.stem.split("seed")[-1]))
    if not files:
        sys.exit(f"preds_{args.mode}_seed*.npz 없음: {args.stepc_dir}")

    cfg_p = args.stepc_dir / f"meanfx_{args.mode}_seed0.json"
    cfg = json.loads(cfg_p.read_text())["config"] if cfg_p.is_file() else {}
    scaffold = bool(cfg.get("scaffold_ldo", False))
    split_key = ds.drug
    if args.mode == "LDO" and scaffold and ds.smiles is not None:
        split_key = m03.scaffold_groups(ds.smiles)[ds.drug]

    print(f"입력     : {out_name} · 약물 {ds.drug_feat.shape[0]} · 라벨 sd {ds.y.std():.4f}")
    print(f"seed     : {len(files)}개 · split {args.mode} scaffold={scaffold}")

    bag = defaultdict(list)
    recs = []
    for f in files:
        z = np.load(f, allow_pickle=True)
        r = {k: z[k] for k in ("y", "naive", "model", "cell", "drug")}
        r["seed"] = f.stem.split("seed")[-1]
        recs.append(r)
        for c, d, m in zip(r["cell"], r["drug"], r["model"]):
            bag[(int(c), int(d))].append(float(m))

    # 세 번째 비교가 교란을 닫는다. gated-vs-floor 가 유의하게 나왔을 때,
    # 그것이 게이트 때문인지 **평가 절반이라는 행 부분집합** 때문인지 구별할
    # 수 없다 — 원래의 ungated-vs-floor 측정(Δ −0.0013, p=0.055)은 전체 테스트
    # 집합에서 나온 값이고 여기 평가는 절반에서 한다. 같은 평가 행에서
    # ungated 와 floor 를 비교해 두면 그 가능성이 닫힌다.
    dirs = {k: args.dump_root / f"gate_{out_name}_{args.mode}_{k}"
            for k in ("gate_vs_floor", "gate_vs_ungated", "ungated_vs_floor")}
    for d in dirs.values():
        d.mkdir(parents=True, exist_ok=True)

    taus, rows, nrows = [], [], []
    for r in recs:
        seed = int(r["seed"])
        y, floor, mod = r["y"].astype(float), r["naive"].astype(float), r["model"].astype(float)
        cell, drug = r["cell"], r["drug"]
        ft = mod - floor                      # f_theta 가 기여한 양

        raw = m18.ensemble_sd(bag, cell, drug, mod, args.min_other_seeds)
        usable = np.isfinite(raw)
        if usable.sum() < 500:
            print(f"  [skip] seed {seed}: 사용 가능한 행 {int(usable.sum())}개", file=sys.stderr)
            continue

        _tr, _va, te = m03.make_split(ds.cell, split_key, args.mode, seed)
        keys = (split_key[te] if args.mode == "LDO"
                else cell if args.mode == "LCO" else np.arange(len(y)))
        is_cal, is_ev = m18.group_split(keys, args.cal_frac,
                                        np.random.default_rng(2000 + seed))
        is_cal &= usable
        is_ev &= usable
        if is_cal.sum() < 200 or is_ev.sum() < 200:
            print(f"  [skip] seed {seed}: 보정/평가 절반이 너무 작다", file=sys.stderr)
            continue

        # tau 는 보정 절반에서만 고른다
        tau, qsel = pick_tau(raw, y, floor, ft, is_cal, args.quantiles)
        taus.append((seed, tau, qsel))

        # --- 중첩 교차검증 (--nested K) --------------------------------------
        # 절반 분할은 평가 행의 절반을 tau 탐색에 써 버린다. 중첩에서는 모든
        # 행이 한 번씩 평가되고, 그 행을 평가할 때 쓰인 tau 는 그 행을 본 적이
        # 없다. 방향·크기가 절반 분할과 같으면 tau 탐색이 결과를 만든 것이
        # 아니고, 달라지면 절반 분할 쪽을 믿지 말아야 한다.
        if args.nested > 1:
            gn = np.zeros(len(y))
            cover = np.zeros(len(y), bool)
            for fit_m, ev_m in group_kfold(keys[usable], args.nested,
                                           np.random.default_rng(3000 + seed)):
                fit_full = np.zeros(len(y), bool); fit_full[usable] = fit_m
                ev_full = np.zeros(len(y), bool); ev_full[usable] = ev_m
                if fit_full.sum() < 200 or ev_full.sum() < 200:
                    continue
                t_k, _ = pick_tau(raw, y, floor, ft, fit_full, args.quantiles)
                gn[ev_full] = (raw[ev_full] > t_k).astype(float)
                cover |= ev_full
            if cover.sum() >= 200:
                gated_n = floor + gn * ft
                nrows.append({
                    "seed": seed, "on_frac": float(gn[cover].mean()),
                    "rmse_floor": rmse(y[cover], floor[cover]),
                    "rmse_model": rmse(y[cover], mod[cover]),
                    "rmse_gated": rmse(y[cover], gated_n[cover]),
                    "n_ev": int(cover.sum()),
                })

        g = (raw > tau).astype(float)
        gated = floor + g * ft
        on = float(g[is_ev].mean())

        rows.append({
            "seed": seed, "tau_q": qsel, "on_frac": on,
            "rmse_floor": rmse(y[is_ev], floor[is_ev]),
            "rmse_model": rmse(y[is_ev], mod[is_ev]),
            "rmse_gated": rmse(y[is_ev], gated[is_ev]),
            "n_ev": int(is_ev.sum()),
        })

        for name, base, top in (("gate_vs_floor", floor, gated),
                                ("gate_vs_ungated", mod, gated),
                                ("ungated_vs_floor", floor, mod)):
            np.savez_compressed(
                dirs[name] / f"preds_{args.mode}_seed{r['seed']}.npz",
                y=y[is_ev].astype(np.float32),
                naive=base[is_ev].astype(np.float32),
                model=top[is_ev].astype(np.float32),
                cell=cell[is_ev], drug=drug[is_ev])

    if not rows:
        sys.exit("사용 가능한 seed 가 없다")


    lines = []

    def emit(s=""):
        lines.append(s)
        print(s)

    import statistics as st
    emit()
    emit("=" * 78)
    emit(f"조건부 f_theta — {out_name} / {args.mode} / {len(rows)} seed")
    emit("=" * 78)
    emit(f"  tau 는 보정 절반(약물 단위 분할)에서 선택 · 평가는 반대 절반")
    emit(f"  선택된 분위 중앙값 {st.median(r['tau_q'] for r in rows):.2f} · "
         f"f_theta 를 켠 비율 {st.mean([r['on_frac'] for r in rows]):.1%}")
    emit()
    emit(f"  {'':10s} {'RMSE':>10s} {'floor 대비':>12s}")
    f_m = st.mean([r["rmse_floor"] for r in rows])
    m_m = st.mean([r["rmse_model"] for r in rows])
    g_m = st.mean([r["rmse_gated"] for r in rows])
    emit(f"  {'floor':10s} {f_m:10.4f} {0.0:+12.4f}")
    emit(f"  {'ungated':10s} {m_m:10.4f} {m_m - f_m:+12.4f}")
    emit(f"  {'gated':10s} {g_m:10.4f} {g_m - f_m:+12.4f}")
    emit()
    emit(f"  게이트 − 무조건: {g_m - m_m:+.4f}  "
         f"({'게이트가 낫다' if g_m < m_m else '게이트가 못하다'})")
    emit(f"  seed 별 게이트 우세: "
         f"{sum(1 for r in rows if r['rmse_gated'] < r['rmse_model'])}/{len(rows)}")
    emit()
    emit(f"  무조건 − floor (같은 평가 행): {m_m - f_m:+.4f}  "
         f"— 게이트 이득이 행 부분집합 효과인지 가리는 대조군")
    emit()
    if nrows:
        nf = st.mean([r["rmse_floor"] for r in nrows])
        nm = st.mean([r["rmse_model"] for r in nrows])
        ng = st.mean([r["rmse_gated"] for r in nrows])
        emit(f"--- 중첩 교차검증 ({args.nested} 폴드, 약물/scaffold 단위) · {len(nrows)} seed ---")
        emit("  모든 행이 한 번씩 평가되고, 그 행을 평가한 tau 는 그 행을 본 적이 없다.")
        emit(f"  {'':10s} {'RMSE':>10s} {'floor 대비':>12s}")
        emit(f"  {'floor':10s} {nf:10.4f} {0.0:+12.4f}")
        emit(f"  {'ungated':10s} {nm:10.4f} {nm - nf:+12.4f}")
        emit(f"  {'gated':10s} {ng:10.4f} {ng - nf:+12.4f}")
        emit(f"  게이트 − 무조건: {ng - nm:+.4f} · "
             f"seed 우세 {sum(1 for r in nrows if r['rmse_gated'] < r['rmse_model'])}/{len(nrows)} · "
             f"켠 비율 {st.mean([r['on_frac'] for r in nrows]):.1%} · 평가 행 {st.mean([r['n_ev'] for r in nrows]):,.0f}")
        emit(f"  읽는 법: 절반 분할의 게이트−무조건 {g_m - m_m:+.4f} 과 방향·크기가 같으면")
        emit("  tau 탐색이 결과를 만든 것이 아니다. 달라지면 절반 분할 쪽을 믿지 않는다.")
        emit()

    emit("  유의성은 08_paired_bootstrap.py 가 판정한다 (약물 cluster bootstrap):")
    for k, d in dirs.items():
        emit(f"    08_paired_bootstrap.py {d} --mode {args.mode}")

    if args.publish:
        ctl = Path(os.environ.get("DRP_CONTROL", str(root / "control")))
        if (ctl / ".git").is_dir():
            (ctl / "results").mkdir(parents=True, exist_ok=True)
            md = ctl / "results" / f"gate_{out_name}_{args.mode}.md"
            md.write_text(
                f"# 조건부 f_theta — {out_name} / {args.mode}\n\n"
                "_generated by 21_gate.py_\n\n"
                "tau 는 보정 절반에서 고르고 반대 절반에서 평가한다. 분할 단위는 약물"
                "(scaffold LDO 면 scaffold)이다.\n\n```\n" + "\n".join(lines) + "\n```\n",
                encoding="utf-8")
            print(f"\npublished: {md}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
