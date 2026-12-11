#!/usr/bin/env python
"""
Aggregate a cross-study run (15_crossstudy.sh) into the two numbers IMPROVE
reports: the absolute score on each unseen study, and the DROP from the
within-study score of the very same fitted model.

    python 16_crossstudy_report.py <run_dir> [--min-n 5] [--publish]

<run_dir> is what 15_crossstudy.sh printed as `output`, e.g.
    ~/drp/results/xs_20261127_1420
The tree beneath it is
    <run_dir>/<RUN>/<TRAIN>/<MODE>/<MODEL>/predictions/predictions_split_N.csv
    <run_dir>/<RUN>/<TRAIN>/<MODE>/<MODEL>/cross_study/cross_study_<TEST>_split_N.csv

Metric definitions are copied from 04_summarize_baselines.py, which copied them
from 03_train_meanfx.py's evaluate(): per-drug and per-cell-line correlations
averaged over groups, never the pooled correlation (inflated by between-drug
variance -- Simpson's paradox). A cross-study number measured differently from
the within-study number is not a drop, it is an artefact.

TWO WAYS TO READ THE DROP, and this script prints both.

  `full`     the whole cross-study file against the whole within-study test
             split. This is what IMPROVE reports, and it conflates two causes:
             the study changed, AND the drug/cell mix changed (CTRPv2 has 545
             drugs; only 84 of them are in GDSC2).
  `matched`  the within-study test rows restricted to the drugs present in that
             cross-study file. Same drug mix on both sides, so what is left is
             the study change itself. This is the number to argue from; it is
             also the stricter one to claim a win on.

A drug missing from `matched` is not an error: drevalpy can only predict pairs
whose cell line and drug both have features, so each cross-study file is
already restricted to the intersection.
"""
from __future__ import annotations

import argparse
import importlib
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

CELL = "cell_line_name"
DRUG = "pubchem_id"
Y = "response"
YHAT = "predictions"
NEEDED = {CELL, DRUG, Y, YHAT}

# Which studies ship LINEAR TPM expression; the rest are already log2. Taken
# verbatim from drevalpy (datasets/featurizer/create_autoencoder_gene_list.py):
#     TPM_DATASETS = {"CTRPv1", "CTRPv2", "CCLE"}
# Measured on this data drop over the 270 landmark genes: CTRPv2/CCLE median
# 56.2, max 20,410; GDSC1/GDSC2 median 7.54, max 13.69. Per-gene correlation
# across shared cell lines is 0.658 median -- the biology agrees, the units do
# not.
#
# Why it matters here. experiment.py:796 loads cross-study features from the
# TEST study's own files and hands them to a model whose scaler was fitted on
# the TRAINING study. Only ae_molgnet_random_forest applies log2(x+1) for TPM
# datasets; RandomForest, GradientBoosting, MultiViewXGBoost and
# MultiViewLightGBM do not. So a TPM-trained tree scoring GDSC2 maps every cell
# line of a gene with mean 126 / sd 369 onto z = -0.32, and what comes out is a
# unit mismatch wearing a generalisation gap for a costume.
#
# Naive* predictors use no cell features, so they are exempt.
TPM_DATASETS = {"CTRPv1", "CTRPv2", "CCLE"}


def scale_mismatch(train: str, test: str) -> bool:
    #: True when the two studies' expression matrices are on different scales.
    return (train in TPM_DATASETS) != (test in TPM_DATASETS)


def uses_features(model: str) -> bool:
    #: Naive* predict from response means alone, so no omics scale applies.
    return not model.startswith("Naive")


XS_RE = re.compile(r"^cross_study_(?P<test>.+)_split_(?P<split>\d+)\.csv$")
PRED_RE = re.compile(r"^predictions_split_(?P<split>\d+)\.csv$")


def grouped_corr(df: pd.DataFrame, key: str, min_n: int) -> float:
    """Mean per-group Pearson over groups with >= min_n points and real spread."""
    out = []
    for _, g in df.groupby(key, sort=False):
        if len(g) < min_n:
            continue
        y, p = g[Y].to_numpy(float), g[YHAT].to_numpy(float)
        # np.unique rather than std: a float std can underflow to 0 on data that
        # does vary, and "two distinct values" is exactly when r is defined.
        if np.unique(y).size < 2 or np.unique(p).size < 2:
            continue
        out.append(float(np.corrcoef(y, p)[0, 1]))
    return float(np.mean(out)) if out else float("nan")


def fold_metrics(df: pd.DataFrame, min_n: int) -> dict[str, float]:
    resid = df[YHAT].to_numpy(float) - df[Y].to_numpy(float)
    return {
        "rmse": float(np.sqrt(np.mean(resid**2))),
        "drug_r": grouped_corr(df, DRUG, min_n),
        "cell_r": grouped_corr(df, CELL, min_n),
        "n": float(len(df)),
        "n_drug": float(df[DRUG].nunique()),
        "n_cell": float(df[CELL].nunique()),
    }


#: local floor 를 out-of-fold 로 낼 때 쓰는 폴드 수와 seed.
#: 폴드를 쓰는 이유는 아래 docstring 에 있다 -- in-sample 평균표는
#: 이기는 것이 당연하므로 비교가 성립하지 않는다.
LOCAL_FLOOR_FOLDS = 5
LOCAL_FLOOR_SEED = 0


def local_floor_preds(df: pd.DataFrame, n_folds: int = LOCAL_FLOOR_FOLDS,
                      seed: int = LOCAL_FLOOR_SEED) -> np.ndarray:
    """목표 연구의 라벨로 직접 적합한 floor 를, 같은 행에서 out-of-fold 로 낸다.

    왜 필요한가. cross 열의 floor 는 *전이된* floor 다 -- 학습 연구에서
    적합한 mu + a_c + b_d 를 그대로 다른 연구에 적용한 것이고, 그 자체가
    ×1.16~×2.04 망가진다. 그것을 이겼다는 말은 망가진 베이스라인을
    이겼다는 말이다. 공정한 비교 대상은 "목표 연구의 라벨을 조금이라도
    가지고 있다면 공짜로 얻는 평균표"다.

    왜 K 폴드인가. 같은 행에 적합해 같은 행에서 평가하면 in-sample 이라
    floor 가 부당하게 강해진다. 폴드를 나눠 각 행을 그 행을 보지 않은
    적합으로만 예측한다. 학습 폴드에 없는 세포주/약물은 count 0 -> 효과
    정확히 0 이고, 이는 03 의 규칙과 같다 (구현도 03 에서 가져온다).

    전제. 이 비교는 목표 연구의 라벨이 일부 있다고 가정한다 -- 바로 그것이
    요점이다. 라벨이 하나도 없으면 전이가 유일한 선택지이고, 있으면
    평균표가 전이된 모델을 이긴다.
    """
    m03 = importlib.import_module("03_train_meanfx")
    cell_codes, cells = pd.factorize(df[CELL], sort=True)
    drug_codes, drugs = pd.factorize(df[DRUG], sort=True)
    y = df[Y].to_numpy(float)
    n = len(y)
    if n < n_folds:
        return np.full(n, np.nan)
    fold = np.empty(n, dtype=int)
    fold[np.random.default_rng(seed).permutation(n)] = np.arange(n) % n_folds
    out = np.full(n, np.nan)
    for k in range(n_folds):
        tr = fold != k
        te = ~tr
        if not tr.any() or not te.any():
            continue
        me = m03.MeanEffects.fit(y[tr], cell_codes[tr], drug_codes[tr],
                                 len(cells), len(drugs))
        out[te] = me.offset(cell_codes[te], drug_codes[te])
    if np.isnan(out).any():
        raise SystemExit("local_floor: 예측되지 않은 행이 남았다 -- 폴드 배정 결함")
    return out


def local_floor_missing(rows, key=("split", "train", "model", "test"),
                        field="scope", cross="cross", floor="local_floor"):
    """local_floor 짝이 없는 점수 행의 키 목록. 빈 리스트면 통과.

    여기 한 번만 구현하고 16·17·19 가 같이 쓴다. cross-study 점수를 내는
    경로가 둘(16 = drevalpy 집계, 17 = Step C 재구현)이라, 가드를 각자
    베껴 두면 한쪽만 고쳐지고 규칙은 절반만 강제된다 -- 사본이 갈라지는
    것이 바로 이 레지스트리가 막으려는 사고다.

    key/field 가 다른 이유는 두 스크립트의 테이블 모양이 다르기 때문이다
    (16 은 scope 로, 17 은 which 로 무엇을 재는지 구분한다).
    """
    rows = [dict(r) for r in rows]
    seen = {v: {tuple(r[k] for k in key) for r in rows if r.get(field) == v}
            for v in (cross, floor)}
    return sorted(seen[cross] - seen[floor])


def pair_set(df: pd.DataFrame) -> set:
    """(cell, drug) 쌍 집합. 모델 간 교집합을 내는 데 쓴다."""
    return set(zip(df[CELL].to_numpy(), df[DRUG].to_numpy()))


def restrict(df: pd.DataFrame, keep: set | None) -> pd.DataFrame:
    """모델 간 공통 행만 남긴다 (규칙 xs-model-rows). keep=None 이면 그대로."""
    if keep is None:
        return df
    idx = pd.MultiIndex.from_arrays([df[CELL], df[DRUG]])
    return df[idx.isin(keep)]


def read(f: Path) -> pd.DataFrame | None:
    df = pd.read_csv(f, dtype={DRUG: str, CELL: str})
    missing = NEEDED - set(df.columns)
    if missing:
        print(f"  [skip] {f.name}: missing {sorted(missing)}", file=sys.stderr)
        return None
    return df.dropna(subset=[Y, YHAT])


def agg(per_fold: list[dict[str, float]], keys=("rmse", "drug_r", "cell_r")) -> dict[str, float]:
    """Mean and sd over folds, nan only when no fold produced the metric."""
    out: dict[str, float] = {"folds": float(len(per_fold))}
    for k in keys:
        v = np.array([d[k] for d in per_fold], float)
        v = v[np.isfinite(v)]
        out[k] = float(v.mean()) if v.size else float("nan")
        out[k + "_sd"] = float(v.std()) if v.size else float("nan")
    for k in ("n", "n_drug", "n_cell"):
        out[k] = float(np.mean([d[k] for d in per_fold]))
    return out


def find_mode_dirs(root: Path) -> list[Path]:
    return sorted(p for p in root.rglob("*") if p.is_dir() and p.name in {"LPO", "LCO", "LDO"})


def main() -> int:
    ap = argparse.ArgumentParser()
    # nargs="*" plus --latest, because a queued follow-up job cannot know the
    # timestamped run dir 15_crossstudy.sh will create. Same trick as
    # 05_report.sh: queue the aggregation now, let it find the run later.
    ap.add_argument("run_dirs", type=Path, nargs="*")
    ap.add_argument("--latest", action="store_true",
                    help="newest $DRP_ROOT/results/xs_* instead of a named dir")
    ap.add_argument("--min-n", type=int, default=5)
    ap.add_argument("--csv", type=Path, help="also write the long table here")
    ap.add_argument("--publish", action="store_true",
                    help="write a markdown summary into the control repo")
    args = ap.parse_args()

    run_dirs = list(args.run_dirs)
    if args.latest:
        import os
        res = Path(os.environ.get("DRP_ROOT", str(Path.home() / "drp"))) / "results"
        cands = sorted((p for p in res.glob("xs_*") if p.is_dir()),
                       key=lambda p: p.stat().st_mtime, reverse=True)
        if not cands:
            sys.exit(f"--latest: {res}/xs_* 에 해당하는 디렉터리가 없다")
        print(f"--latest -> {cands[0]}")
        run_dirs.append(cands[0])
    if not run_dirs:
        sys.exit("run_dir 를 지정하거나 --latest 를 쓰라")

    mode_dirs: list[Path] = []
    for rd in run_dirs:
        root = rd.expanduser()
        if not root.is_dir():
            sys.exit(f"not a directory: {root}")
        found = find_mode_dirs(root)
        if not found:
            print(f"  [warn] no LPO/LCO/LDO under {root}", file=sys.stderr)
        mode_dirs.extend(found)
    if not mode_dirs:
        sys.exit("no split-mode directories found")

    rows: list[dict] = []
    problems: list[str] = []
    row_matched: list[str] = []

    for mode_dir in mode_dirs:
        mode = mode_dir.name
        train = mode_dir.parent.name
        model_dirs = [q for q in sorted(mode_dir.iterdir())
                      if q.is_dir() and q.name not in {"splits"}]

        # --- 1차: 모델 간 공통 행 (규칙 xs-model-rows) ---------------------
        # 트리는 피처가 없는 행을 떨어뜨리고 Naive* 는 떨어뜨리지 않는다.
        # 그래서 한 보고서 안에서 트리 230,828행과 naive 236,326행을 나란히
        # 놓고 "floor 아래"를 판정한 적이 있다 (2026-12-09, 25_xs_agreement.py
        # 가 드러냈다). 빠진 행은 피처 결측이라 무작위가 아니므로, 작은
        # margin 은 그 차이만으로 생길 수 있다. 비교 전에 교집합으로 좁힌다.
        #
        # 파일을 두 번 읽는 쪽을 택했다 -- 모든 프레임을 메모리에 들고 있으면
        # 수 GB 가 되고, 다시 읽는 비용은 1분이면 끝난다.
        w_sets: dict[str, list[set]] = defaultdict(list)
        x_sets: dict[tuple, list[set]] = defaultdict(list)
        for model_dir in model_dirs:
            for f in sorted((model_dir / "predictions").glob("predictions_split_*.csv")):
                if (m := PRED_RE.match(f.name)) and (d := read(f)) is not None:
                    w_sets[m["split"]].append(pair_set(d))
            xd = model_dir / "cross_study"
            if xd.is_dir():
                for f in sorted(xd.glob("cross_study_*_split_*.csv")):
                    if (m := XS_RE.match(f.name)) and (d := read(f)) is not None:
                        x_sets[(m["test"], m["split"])].append(pair_set(d))
        common_w = {k: set.intersection(*v) for k, v in w_sets.items() if v}
        common_x = {k: set.intersection(*v) for k, v in x_sets.items() if v}
        for lbl, sets, common in (("within", w_sets, common_w),
                                  ("cross", x_sets, common_x)):
            for k, v in sorted(sets.items(), key=lambda kv: str(kv[0])):
                sizes = {len(q) for q in v}
                if len(sizes) > 1:
                    row_matched.append(
                        f"{mode}/{train} {lbl} {k}: 모델 간 채점 행 "
                        f"{min(sizes):,}~{max(sizes):,} -> 교집합 "
                        f"{len(common[k]):,} 로 좁혔다")

        # --- 2차: 공통 행에서만 채점 --------------------------------------
        for model_dir in model_dirs:
            model = model_dir.name

            within_files = {}
            for f in sorted((model_dir / "predictions").glob("predictions_split_*.csv")):
                if m := PRED_RE.match(f.name):
                    within_files[m["split"]] = f
            if not within_files:
                continue
            within_frames = {}
            for sp_, f in within_files.items():
                d = read(f)
                if d is None:
                    continue
                d = restrict(d, common_w.get(sp_))
                if len(d):
                    within_frames[sp_] = d
            if not within_frames:
                continue
            w_full = agg([fold_metrics(d, args.min_n) for d in within_frames.values()])
            rows.append({"split": mode, "train": train, "model": model,
                         "test": train, "scope": "within", "basis": "full", **w_full})

            xs_dir = model_dir / "cross_study"
            by_test: dict[str, dict[str, Path]] = defaultdict(dict)
            if xs_dir.is_dir():
                for f in sorted(xs_dir.glob("cross_study_*_split_*.csv")):
                    if m := XS_RE.match(f.name):
                        by_test[m["test"]][m["split"]] = f
            if not by_test:
                problems.append(f"{mode}/{model}: cross_study 예측이 없다")
                continue

            for test, files in sorted(by_test.items()):
                xs_folds, matched_folds, lf_folds = [], [], []
                for split, f in sorted(files.items()):
                    dx = read(f)
                    if dx is None:
                        continue
                    dx = restrict(dx, common_x.get((test, split)))
                    if dx.empty:
                        continue
                    xs_folds.append(fold_metrics(dx, args.min_n))
                    # 전이된 floor 가 아니라 목표 연구에서 직접 적합한 floor.
                    # 같은 파일의 같은 행에서 내므로 쌍 비교가 성립한다.
                    dl = dx.copy()
                    dl[YHAT] = local_floor_preds(dl)
                    lf_folds.append(fold_metrics(dl, args.min_n))
                    # Same drugs on both sides, so the study change is what is
                    # left. Keyed per fold: each fold has its own test split.
                    dw = within_frames.get(split)
                    if dw is not None:
                        keep = dw[dw[DRUG].isin(set(dx[DRUG].unique()))]
                        if len(keep):
                            matched_folds.append(fold_metrics(keep, args.min_n))
                if not xs_folds:
                    problems.append(f"{mode}/{model}/{test}: 읽을 수 있는 fold 가 없다")
                    continue
                if len(xs_folds) != len(within_frames):
                    problems.append(
                        f"{mode}/{model}/{test}: cross-study fold {len(xs_folds)} "
                        f"\u2260 within-study fold {len(within_frames)}")
                rows.append({"split": mode, "train": train, "model": model,
                             "test": test, "scope": "cross", "basis": "full",
                             **agg(xs_folds)})
                if lf_folds:
                    rows.append({"split": mode, "train": train, "model": model,
                                 "test": test, "scope": "local_floor",
                                 "basis": "full", **agg(lf_folds)})
                if matched_folds:
                    rows.append({"split": mode, "train": train, "model": model,
                                 "test": test, "scope": "within", "basis": f"matched:{test}",
                                 **agg(matched_folds)})

    if not rows:
        sys.exit("no predictions found")

    tab = pd.DataFrame(rows)

    # 미강제였던 규칙 xs-local-floor 를 여기서 강제한다. cross 행이 있으면
    # 그에 대응하는 local_floor 행이 반드시 있어야 하고, 없으면 보고서를
    # 내지 않는다 -- 산문으로만 적어 둔 규칙은 지켜지지 않는다 (§05-2).
    if missing_lf := local_floor_missing(tab.to_dict("records")):
        sys.exit("local_floor 열이 없는 cross 행이 있다 -- 보고서를 내지 않는다.\n"
                 + "\n".join(f"  {k}" for k in missing_lf[:10]))

    if args.csv:
        args.csv.parent.mkdir(parents=True, exist_ok=True)
        tab.to_csv(args.csv, index=False)
        print(f"wrote {args.csv}")

    lines: list[str] = []

    def emit(s: str = "") -> None:
        lines.append(s)
        print(s)

    for (mode, train), sub in tab.groupby(["split", "train"], sort=True):
        emit()
        emit("=" * 78)
        emit(f"{train} / {mode} — cross-study 일반화")
        emit("=" * 78)
        tests = sorted(set(sub[sub.scope == "cross"]["test"]))
        models = sorted(set(sub["model"]))
        bad_tests = [t for t in tests if scale_mismatch(train, t)]
        if bad_tests:
            emit()
            emit("  !! 발현 스케일 불일치: " + ", ".join(bad_tests))
            emit(f"     {train} 은 {'선형 TPM' if train in TPM_DATASETS else 'log2'} 이고 "
                 f"위 연구들은 {'log2' if train in TPM_DATASETS else '선형 TPM'} 이다.")
            emit("     drevalpy 는 cross-study 특징을 테스트 연구 자기 파일에서 읽어")
            emit("     학습 연구로 맞춘 스케일러에 그대로 통과시킨다 (experiment.py:796).")
            emit("     네 트리 모델은 log2 보정을 하지 않는다 — 해당 열은 단위 오차이고")
            emit("     일반화 낙폭으로 읽으면 안 된다. 표에서 ! 로 표시된다.")
            emit("     Naive* 는 세포 특징을 쓰지 않으므로 유효하다.")

        for metric, better in (("rmse", "low"), ("drug_r", "high"), ("cell_r", "high")):
            emit()
            emit(f"--- {metric}  ({'낮을수록' if better == 'low' else '높을수록'} 좋다) ---")
            hdr = f"  {'model':28s} {'within':>9s}"
            for t in tests:
                hdr += f" {t:>9s} {'Δfull':>8s} {'Δmatch':>8s}"
            emit(hdr)
            for model in models:
                mrow = sub[(sub.model == model) & (sub.scope == "within") & (sub.basis == "full")]
                if mrow.empty:
                    continue
                w = float(mrow.iloc[0][metric])
                line = f"  {model:28s} {w:9.4f}"
                for t in tests:
                    c = sub[(sub.model == model) & (sub.scope == "cross") & (sub.test == t)]
                    mm = sub[(sub.model == model) & (sub.basis == f"matched:{t}")]
                    if c.empty:
                        line += f" {'—':>9s} {'—':>8s} {'—':>8s}"
                        continue
                    cv = float(c.iloc[0][metric])
                    # Drop is always "how much worse", sign-corrected per metric,
                    # so a positive number means degraded in every column here.
                    d_full = (cv - w) if better == "low" else (w - cv)
                    if mm.empty or not np.isfinite(float(mm.iloc[0][metric])):
                        d_m = float("nan")
                    else:
                        wm = float(mm.iloc[0][metric])
                        d_m = (cv - wm) if better == "low" else (wm - cv)
                    # A nan delta is a metric that is undefined for this
                    # model by identity (e.g. per-drug r for NaiveDrugMean,
                    # whose prediction is constant within a drug), not a
                    # failure. Printing "+nan" invites it to be read as a value.
                    def fmt(v: float) -> str:
                        return f"{v:+8.4f}" if np.isfinite(v) else f"{'—':>8s}"
                    bad = scale_mismatch(train, t) and uses_features(model)
                    line += f" {cv:8.4f}{'!' if bad else ' '} {fmt(d_full)} {fmt(d_m)}"
                emit(line)

            if metric == "rmse":
                emit("    Δ: 양수 = 연구가 바뀌면서 나빠졌다.  Δmatch 는 within 쪽을")
                emit("    해당 cross-study 파일의 약물로 제한한 값과 비교한 것이다.")

        # The floor transfers too, and it has no omics or SMILES to overfit.
        emit()
        floor = sub[(sub.model == "NaiveMeanEffectsPredictor") & (sub.scope == "cross")]
        if floor.empty:
            emit("  [경고] cross-study 에 NaiveMeanEffects floor 가 없다 — 비교 기준이 없다.")
        else:
            for t in tests:
                f_ = floor[floor.test == t]
                if f_.empty:
                    continue
                f_rmse = float(f_.iloc[0]["rmse"])
                cand = sub[(sub.scope == "cross") & (sub.test == t)
                           & (sub.model != "NaiveMeanEffectsPredictor")]
                if scale_mismatch(train, t):
                    cand = cand[~cand["model"].map(uses_features)]
                    if cand.empty:
                        emit(f"  {t}: 스케일 불일치로 특징 사용 모델은 비교 불가. "
                             f"floor rmse {f_rmse:.4f} 만 유효하다.")
                        continue
                if cand.empty:
                    continue
                best = cand.loc[cand["rmse"].idxmin()]
                verdict = ("floor 아래" if float(best["rmse"]) < f_rmse else "floor 를 못 넘었다")
                emit(f"  {t}: floor rmse {f_rmse:.4f} · 최고 {best['model']} "
                     f"{float(best['rmse']):.4f} → {verdict}")
                emit(f"      (n={int(f_.iloc[0]['n'])}, 약물 {int(f_.iloc[0]['n_drug'])}, "
                     f"세포주 {int(f_.iloc[0]['n_cell'])})")
                # 위의 floor 는 *전이된* floor 다. 목표 연구에서 직접 적합한
                # floor 와도 비교해야 비교가 성립한다 (규칙 xs-local-floor).
                lf = sub[(sub.scope == "local_floor") & (sub.test == t)]
                if not lf.empty:
                    l_rmse = float(lf["rmse"].mean())
                    ratio = f_rmse / l_rmse if l_rmse else float("nan")
                    gap = 100.0 * (float(best["rmse"]) - l_rmse) / l_rmse if l_rmse else float("nan")
                    emit(f"      local floor {l_rmse:.4f} (목표 연구 라벨로 직접 적합, "
                         f"out-of-fold {LOCAL_FLOOR_FOLDS}폴드)")
                    emit(f"      → 전이된 floor 는 local 의 ×{ratio:.2f} 로 망가져 있다. "
                         f"최고 모델은 local floor 에 {gap:+.1f}% 로 진다.")

    emit()
    if row_matched:
        emit("모델 간 행 집합이 달라 교집합으로 좁힌 비교 (규칙 xs-model-rows):")
        for r in row_matched:
            emit(f"  {r}")
        emit("  좁히지 않으면 모델끼리 다른 모집단을 비교하게 된다 — 작은")
        emit("  margin 은 그 차이만으로 생길 수 있다.")
        emit()
    if problems:
        emit("문제:")
        for p in problems:
            emit(f"  - {p}")
    else:
        emit("fold 수와 floor 존재 확인 — 이상 없음.")

    emit()
    emit("읽는 순서: ① cross-study 절대 점수가 floor 아래인가  ② Δmatch 가 모델 간")
    emit("다른가 (덜 떨어지는 모델이 진짜 주장거리다)  ③ CCLE 는 약물 24개라 참고용.")

    if args.publish:
        import os
        ctl = Path(os.environ.get("DRP_CONTROL", str(Path.home() / "drp" / "control")))
        if (ctl / ".git").is_dir():
            (ctl / "results").mkdir(parents=True, exist_ok=True)
            name = "_".join(sorted(set(tab["train"]))) + "_" + "_".join(sorted(set(tab["split"])))
            md = ctl / "results" / f"crossstudy_{name}.md"
            md.write_text(
                f"# Cross-study 일반화 — {name}\n\n"
                f"_generated by 16_crossstudy_report.py_\n\n"
                "학습 연구 내부 점수와 처음 보는 연구의 점수를 같은 모델에서 나란히 본다.\n"
                "Δfull 은 IMPROVE 방식, Δmatch 는 within 쪽을 같은 약물로 제한한 값이다.\n\n"
                "```\n" + "\n".join(lines) + "\n```\n", encoding="utf-8")
            print(f"\npublished: {md}")
        else:
            print(f"\n[warn] control repo 없음: {ctl}", file=sys.stderr)

    return 2 if problems else 0


if __name__ == "__main__":
    raise SystemExit(main())
