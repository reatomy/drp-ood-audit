#!/usr/bin/env python
"""
Check the experimental setup for the failures that do not announce themselves.

    10_audit.py [DATASET]        default GDSC2

Queueable:
    script: 10_audit.py
    args: GDSC2

Every mistake this project has actually made ran to completion, printed no
error and returned rc=0:

  * baselines trained on 13 of 17,737 expression columns, because the shipped
    gene list is the TOY one;
  * baselines predicted LN_IC50 (sd 2.55) while Step C predicted AUC (sd 0.15),
    so two RMSEs that look comparable are not;
  * a sub-step died inside a script that ends with `|| true`, and the job still
    reported success.

None of these is a crash, so nothing catches them except looking. This looks,
every time, in one command. It infers what each run ACTUALLY did from its
stored artefacts rather than from what the job file said it should do.

Exit code 1 if any check FAILs, so jobd reports it as a failed job and the
failure reaches the webhook.
"""
from __future__ import annotations

import glob
import json
import os
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(os.environ.get("DRP_ROOT", str(Path.home() / "drp")))
DATA = ROOT / "data" / "drevalpy"
PROC = ROOT / "data" / "processed"
RESULTS = ROOT / "results"
CONTROL = ROOT / "control"
TOY_GENE_COUNT = 13

MEASURE_COLS = ["LN_IC50", "EC50", "IC50", "pEC50", "AUC", "response"]

FAILS: list[str] = []
WARNS: list[str] = []


def ok(msg: str) -> None:
    print(f"  [OK]   {msg}")


def warn(msg: str) -> None:
    print(f"  [WARN] {msg}")
    WARNS.append(msg)


def fail(msg: str) -> None:
    print(f"  [FAIL] {msg}")
    FAILS.append(msg)


def head(title: str) -> None:
    print(f"\n{'=' * 78}\n{title}\n{'=' * 78}")


# ---------------------------------------------------------------- 1. 유전자
def gene_count(name: str) -> int | None:
    p = DATA / "meta" / "gene_lists" / f"{name}.csv"
    return (sum(1 for _ in p.open()) - 1) if p.is_file() else None


def check_gene_list() -> None:
    """The invariant is NOT 'landmark_genes.csv has many genes'.

    That file is data: drevalpy re-downloads the meta directory on essentially
    every dataset load, both published archives ship a 13-gene version, so it
    is 13 again seconds after any local edit and will stay 13 forever. Checking
    it would fail permanently and train us to ignore the audit.

    What actually decides which genes a model sees is the NAME it reads from
    drevalpy/models/*/hyperparameters.yaml, which lives in site-packages and is
    not re-downloaded. So: check the name, then check that the list that name
    points at is big enough.
    """
    head("1. 모델이 가리키는 유전자 목록")

    # The audit runs in the main env (Python 3.14) while drevalpy lives in the
    # eval env (3.12), so importing it here fails. Find it on disk instead.
    root = None
    for cand in sorted(ROOT.glob("condaenv-eval/lib/python*/site-packages/drevalpy")):
        root = cand
        break
    if root is None:
        try:
            import drevalpy
            root = Path(drevalpy.__file__).parent
        except ImportError:
            warn("drevalpy 설치 경로를 찾지 못했다 — 1절 생략")
            return

    import re
    names: dict[str, list[str]] = {}
    for y in sorted(root.glob("models/*/hyperparameters.yaml")):
        for m in re.findall(r"\b(landmark_genes\w*)", y.read_text()):
            names.setdefault(m, []).append(y.parent.name)
    if not names:
        warn("hyperparameters.yaml 에서 유전자 목록 참조를 찾지 못했다")
        return

    for name, where in sorted(names.items()):
        n = gene_count(name)
        label = f"{name} ({n}개) <- {', '.join(sorted(set(where)))}"
        if n is None:
            fail(f"{name} 파일이 없다 — 모델이 존재하지 않는 목록을 가리킨다: {label}")
        elif n <= TOY_GENE_COUNT:
            fail(f"모델이 toy 목록을 가리킨다: {label}. "
                 f"11_fix_hparams_genelist.py 를 실행하라. "
                 f"이 상태로 돌린 트리·선형 베이스라인은 무효다.")
        elif n < 100:
            warn(f"목록이 작다: {label} — 의도한 것인지 확인하라")
        else:
            ok(f"{label}")

    patch = root / "models" / "GENE_LIST_PATCH.md"
    if patch.is_file():
        when = next((ln.strip() for ln in patch.open() if ln.startswith("- 교체 시각")), "")
        ok(f"하이퍼파라미터 교체 기록 있음 {when}")

    # Informational, so nobody re-opens this investigation: the data file is
    # expected to be toy and that is fine now.
    n_raw = gene_count("landmark_genes")
    if n_raw == TOY_GENE_COUNT:
        print(f"  [info] meta/gene_lists/landmark_genes.csv 는 {n_raw}개(toy)다. "
              f"배포본이 그렇고 매 로드마다 복원되므로 정상이다 — 모델이 이걸 "
              f"가리키지 않는 한 문제가 아니다.")


# ------------------------------------------------- 2. 각 measure 컬럼의 분산
def measure_scales(dataset: str) -> dict[str, float]:
    """sd of every candidate response column, for inferring what a run predicted."""
    src = DATA / dataset / f"{dataset}.csv"
    if not src.is_file():
        return {}
    cols = pd.read_csv(src, nrows=0).columns
    want = [c for c in cols
            if any(c == m or c == f"{m}_curvecurator" for m in MEASURE_COLS)]
    if not want:
        return {}
    df = pd.read_csv(src, usecols=want, low_memory=False)
    out = {}
    for c in want:
        s = pd.to_numeric(df[c], errors="coerce").dropna()
        if len(s) > 100 and s.std() > 0:
            out[c] = float(s.std())
    return out


def infer_measure(resp_sd: float, scales: dict[str, float]) -> tuple[str, float]:
    """Closest candidate column by relative difference in sd."""
    if not scales:
        return "?", float("inf")
    name = min(scales, key=lambda c: abs(np.log(scales[c] / resp_sd)))
    return name, abs(np.log(scales[name] / resp_sd))


# ------------------------------------------------------- 3. 베이스라인 실행
def check_baseline_runs(dataset: str, scales: dict[str, float]) -> dict[str, str]:
    head(f"2. 베이스라인 실행 — 실제로 무엇을 예측했나 ({dataset})")
    seen: dict[str, str] = {}
    runs = sorted(glob.glob(str(RESULTS / "base_*" / "base_*" / dataset)), reverse=True)
    if not runs:
        warn("베이스라인 실행 결과가 없다")
        return seen
    for run in runs:
        for mode_dir in sorted(Path(run).iterdir()):
            if not mode_dir.is_dir() or mode_dir.name not in {"LPO", "LCO", "LDO"}:
                continue
            key = mode_dir.name
            pred = next(iter(sorted(mode_dir.glob("*/predictions/predictions_split_0.csv"))), None)
            if pred is None:
                continue
            sd = float(pd.read_csv(pred)["response"].std())
            meas, dist = infer_measure(sd, scales)
            tag = f"{Path(run).parent.name}/{key}"
            genes = "?"
            for hp in sorted(mode_dir.glob("*/best_hpams/best_hpams_split_0.json")):
                try:
                    d = json.loads(hp.read_text())
                except Exception:
                    continue
                gl = (d.get("view_configs") or {}).get("gene_lists") or d.get("gene_lists")
                if isinstance(gl, dict) and gl.get("gene_expression"):
                    genes = f"{gl['gene_expression']} ({hp.parent.parent.name})"
                    break
            newest = key not in seen
            mark = " <- 최신" if newest else ""
            if newest:
                seen[key] = meas
            conf = "" if dist < 0.15 else "  (불확실)"
            print(f"  {tag:28s} response sd={sd:7.4f} -> {meas}{conf}"
                  f"  gene_list={genes}{mark}")
    return seen


# ------------------------------------------------------------ 4. Step C 입력
def check_stepc_inputs(dataset: str) -> dict[str, dict]:
    head("3. Step C 입력")
    found = {}
    for m in sorted(PROC.glob("*/manifest.json")):
        d = json.loads(m.read_text())
        found[m.parent.name] = d
        print(f"  {m.parent.name:18s} label={d.get('label')}  "
              f"drug={d.get('drug_features')}  genes={d.get('gene_list')}  "
              f"dims={d.get('cell_dim')}x{d.get('drug_dim')}  pairs={d.get('n_pairs'):,}")
        cov = str(d.get("smiles_coverage", ""))
        if "/" in cov:
            have, tot = (int(x) for x in cov.split("/"))
            if have < tot:
                warn(f"{m.parent.name}: SMILES 누락 {tot - have}/{tot} — "
                     f"scaffold 분할에서 한 그룹으로 묶인다")
        if int(d.get("cell_dim", 0)) <= TOY_GENE_COUNT:
            msg = f"{m.parent.name}: cell_dim={d.get('cell_dim')} — toy 유전자 목록으로 만들어졌다"
            (fail if m.parent.name.startswith(dataset) else warn)(
                msg if m.parent.name.startswith(dataset) else msg + " (감사 대상 아님, 과거 기록)")
    if not found:
        warn("Step C 입력이 없다 (06_prepare_stepc_data.py 미실행)")
    return found


# -------------------------------------------------------- 5. 축이 일치하는가
def check_axis_consistency(base: dict[str, str], stepc: dict[str, dict], dataset: str) -> None:
    head("4. 베이스라인과 Step C가 같은 축을 쓰는가")
    man = stepc.get(dataset)
    if not man or not base:
        warn("비교할 짝이 없다")
        return
    label = str(man.get("label", ""))
    for mode, meas in sorted(base.items()):
        same = meas.rstrip("_curvecurator") == label.rstrip("_curvecurator") or meas == label
        if same:
            ok(f"{mode}: 베이스라인 {meas} == Step C {label}")
        else:
            fail(f"{mode}: 베이스라인은 {meas}, Step C는 {label} — "
                 f"RMSE를 비교할 수 없다. 02_baselines.sh 에 --measure 를 맞춰라")


# --------------------------------------------- 6. rc=0 안에 삼켜진 실패 찾기
ERROR_PAT = re.compile(
    r"No such option|Traceback \(most recent call last\)|^FAILED|"
    r"command not found|AssertionError|ImportError|FATAL",
    re.M)


def check_swallowed_errors() -> None:
    head("5. rc=0 으로 끝났지만 내부에서 실패한 작업")
    logs = sorted(CONTROL.glob("results/*.log"))
    if not logs:
        warn("작업 로그가 없다")
        return
    clean = 0
    for f in logs:
        txt = f.read_text(errors="replace")
        m = re.search(r"^# rc\s*:\s*(\d+)", txt, re.M)
        if not m:
            continue
        rc = int(m.group(1))
        hits = sorted(set(ERROR_PAT.findall(txt)))
        if rc == 0 and hits:
            warn(f"{f.name}: rc=0 이지만 내부에 {hits} 가 있다 — 보조 단계가 조용히 실패했다")
        elif rc != 0:
            print(f"  [info] {f.name}: rc={rc}")
        else:
            clean += 1
    ok(f"{clean}개 로그는 rc=0 이고 내부 오류 흔적도 없다")


# ------------------------------------------------- 6. 실행이 끝까지 갔는가
def check_run_completeness(dataset: str) -> None:
    """A timed-out run still writes a results tree; the table it produces looks
    ordinary. The tell is uneven fold counts, or a missing floor model."""
    head("6. 베이스라인 실행이 끝까지 갔는가")
    runs = sorted(glob.glob(str(RESULTS / "base_*" / "base_*" / dataset)), reverse=True)
    newest: dict[str, Path] = {}
    for run in runs:
        for mode_dir in sorted(Path(run).iterdir()):
            if mode_dir.is_dir() and mode_dir.name in {"LPO", "LCO", "LDO"}:
                newest.setdefault(mode_dir.name, mode_dir)
    if not newest:
        warn("베이스라인 실행이 없다")
        return
    for mode, d in sorted(newest.items()):
        counts = {}
        for model_dir in sorted(p for p in d.iterdir() if p.is_dir() and p.name != "splits"):
            counts[model_dir.name] = len(list((model_dir / "predictions").glob("predictions_split_*.csv")))
        if not counts:
            warn(f"{mode}: 예측 결과가 없다")
            continue
        expected = max(counts.values())
        short = {m: n for m, n in counts.items() if n < expected}
        if "NaiveMeanEffectsPredictor" not in counts:
            fail(f"{mode}: floor(NaiveMeanEffectsPredictor)가 없다 — 실행이 중단됐다. "
                 f"이 split의 'floor 대비' 수치는 쓸 수 없다")
        elif short:
            fail(f"{mode}: fold 수가 불균일하다 {short} (최대 {expected}) — "
                 f"타임아웃으로 일부 모델이 끝나지 못했다")
        else:
            ok(f"{mode}: 모델 {len(counts)}개 모두 {expected}/{expected} fold")


def main() -> int:
    dataset = sys.argv[1] if len(sys.argv) > 1 else "GDSC2"
    print(f"설정 감사 — dataset={dataset}  root={ROOT}")
    check_gene_list()
    scales = measure_scales(dataset)
    if scales:
        head("참고: 각 measure 컬럼의 표준편차")
        for c, v in sorted(scales.items(), key=lambda kv: -kv[1]):
            print(f"  {c:28s} sd={v:8.4f}")
    base = check_baseline_runs(dataset, scales)
    stepc = check_stepc_inputs(dataset)
    check_axis_consistency(base, stepc, dataset)
    check_swallowed_errors()
    check_run_completeness(dataset)

    head("요약")
    print(f"  FAIL {len(FAILS)}건 · WARN {len(WARNS)}건")
    for m in FAILS:
        print(f"    FAIL: {m}")
    for m in WARNS:
        print(f"    WARN: {m}")
    if FAILS:
        print("\n  이 상태로 나온 수치는 사용하지 말 것.")
        return 1
    print("\n  설정에서 발견된 치명적 문제 없음. "
          "(이 감사는 설정을 보는 것이지 결과가 맞다고 보증하지 않는다.)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
