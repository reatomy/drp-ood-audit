#!/usr/bin/env python
"""
프로토콜 규칙을 데이터로 들고, 강제되지 않는 규칙의 수에 래칫을 건다.

    19_protocol_check.py                 # 레지스트리와 커버리지만
    19_protocol_check.py --run <run_dir> --train-data <processed_dir>
    19_protocol_check.py --self-test     # 순수 함수 단위 테스트 (서버 불필요)

WHY THIS FILE EXISTS. Three times now a rule was learned, written into the
design document in prose, and then broken again by the next script:

  * the label axis -- §03 says "AUC is the target"; one of the two pipelines
    trained on LN_IC50 anyway, and 18 hours of trees were discarded.
  * the gene list -- §05-1 is an entire section about it; 06's default argument
    still pointed at the permanently-toy file afterwards.
  * cross-study overlap removal -- drevalpy's rule was read, understood, and
    written down in a job file ON THE DAY BEFORE 17_stepc_crossstudy.py was
    written without it.

The third is the one that settles the argument: the knowledge was present and
recorded. Prose does not execute. What has actually caught things in this
project is executable: 10_audit.py reconstructing what a run really did, 17's
scaler-reproduction guard, 15's column preflight, the naive-predictor
identities, 18's local synthetic tests.

So the rule registry below is DATA, every entry names the check that enforces
it, and `coverage` counts the entries that have none. That count is a ratchet:
it is compared against PROTOCOL_BASELINE and this script exits non-zero if it
has grown. Adding a lesson in prose alone now makes a tool complain, which is
the behaviour prose cannot produce by itself.

The checks are pure functions over already-stored artifacts wherever possible,
so they are unit-testable with no server (--self-test) and cannot themselves
become the thing that silently rots.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np


def load_sibling(name: str, stem: str):
    """Import a sibling script, or None.

    Returns None on ANY failure instead of raising: this file has to run on a
    laptop with no scipy as well as on the server, and a cross-checking helper
    must never be the reason the checker itself cannot start. A missing sibling
    downgrades one comparison to SKIP; it does not hide a violation, because
    every rule that matters is checked by a pure function in this file.
    """
    path = Path(__file__).resolve().parent / name
    if not path.is_file():
        return None
    try:
        spec = importlib.util.spec_from_file_location(stem, path)
        if spec is None or spec.loader is None:
            return None
        mod = importlib.util.module_from_spec(spec)
        sys.modules[stem] = mod
        spec.loader.exec_module(mod)
        return mod
    except Exception as e:          # noqa: BLE001 - deliberately broad
        print(f"SKIP  {name} import 실패 ({type(e).__name__}: {e})")
        return None


# ---------------------------------------------------------------------------
# 순수 검사 함수들 — 전부 --self-test 로 서버 없이 검증된다
# ---------------------------------------------------------------------------
# 발현 스케일. drevalpy 의 상수를 그대로 쓰는 것이 원칙이지만 import 가
# 불가능한 환경에서도 이 파일이 혼자 돌아야 하므로 사본을 둔다. 사본이 원본과
# 어긋나는 것이 바로 이 파일이 막으려는 종류의 사고이므로, 16 을 import 할 수
# 있으면 두 값이 같은지 검사한다(check_scale_constant_agreement).
TPM_DATASETS = {"CTRPv1", "CTRPv2", "CCLE"}


def scale_mismatch(train: str, test: str) -> bool:
    return (train in TPM_DATASETS) != (test in TPM_DATASETS)


def zero_vector_rows(X: np.ndarray) -> np.ndarray:
    """0 벡터인 행의 인덱스. 결측을 0 으로 채우면 전부 '동일'해진다."""
    return np.flatnonzero(np.abs(np.asarray(X, float)).sum(axis=1) == 0)


def overlap_remaining(train_pairs: set, scored_pairs: set) -> set:
    """cross-study 채점 집합에 남아 있는 학습 쌍.

    drevalpy 는 LPO cross-study 에서 이것을 제거한다 (experiment.py:821-827).
    남아 있으면 모델이 외운 쌍이 전이 점수를 올린다.
    """
    return train_pairs & scored_pairs


def axis_mismatch(a: str | None, b: str | None) -> bool:
    """두 파이프라인이 같은 라벨 컬럼을 쓰는가. 이름이 같아야 축이 같다."""
    return (a or "") != (b or "")


def groups_disjoint(keys: np.ndarray, mask_a: np.ndarray, mask_b: np.ndarray) -> bool:
    """보정/평가 분할이 그룹 단위로 분리됐는가 (18_conformal.py 의 전제)."""
    return len(set(np.asarray(keys)[mask_a].tolist())
               & set(np.asarray(keys)[mask_b].tolist())) == 0


def naive_identity_violations(rows: list[dict], tol: float = 2e-3) -> list[str]:
    """거의 공짜인 정합성 검사 두 개.

    rows: [{"model": 이름, "drug_r": float, "cell_r": float}, ...]
      per-drug r:  NaiveMeanEffects ≈ NaiveCellLineMean
          (약물 내에서 b_d 는 상수 → μ+a_c+b_d 와 μ+a_c 의 약물 내 상관이 같다)
      per-cell r:  NaiveMeanEffects ≈ NaiveDrugMean
          (세포 내에서 a_c 는 상수 → 같은 이유)

    항등식이 아니라 근사다. drevalpy 의 NaiveCellLineMean 은 **세포주 평균**을
    예측하고 NaiveMeanEffects 의 a_c 는 b_d 를 감안한 **가법 세포주 효과**다.
    두 추정량은 설계가 균형 잡혔을 때만 정확히 일치한다. 실측: GDSC2 내부에서는
    소수점 넷째 자리까지 같았고(0.2469), GDSC1 로 전이하면 0.1882 대 0.1872 로
    0.0010 벌어졌다. 모델별 채점 행 수는 네 naive 가 모두 236,349 로 동일함을
    확인했으므로 행 집합 차이 때문은 아니다.

    그래서 tol 은 1e-4 가 아니라 2e-3 이다. 1e-4 로 두면 정상적인 전이 표마다
    FAIL 이 나서 아무도 보지 않게 되고, 그것이 §05-1 에서 유전자 검사를 다시
    설계한 것과 같은 실패다 — 영원히 FAIL 하는 검사는 검사가 아니다.
    0.0010 수준은 통과시키고, 지표 계산이 실제로 틀렸을 때 생기는 자릿수 차이는
    여전히 잡는다.
    """
    g = {r["model"]: r for r in rows}
    out: list[str] = []
    for metric, m1, m2 in (("drug_r", "NaiveMeanEffectsPredictor", "NaiveCellLineMeanPredictor"),
                           ("cell_r", "NaiveMeanEffectsPredictor", "NaiveDrugMeanPredictor")):
        if m1 not in g or m2 not in g:
            continue
        v1, v2 = g[m1].get(metric), g[m2].get(metric)
        if v1 is None or v2 is None:
            continue
        if not (np.isnan(v1) and np.isnan(v2)) and abs(float(v1) - float(v2)) > tol:
            out.append(f"{metric}: {m1} {v1:.6f} != {m2} {v2:.6f} (항등식 위반)")
    return out


# ---------------------------------------------------------------------------
# 규칙 레지스트리 — 데이터다
def no_clobber(name: str, text: str) -> list[str]:
    """규칙 raw-preserved: 다음 실행이 원 출력·요약을 지우는 패턴을 찾는다.

    26: 고정 이름 출력 파일을 실행마다 비우는 것 (`: > "$OUT"` + 날짜 없는 OUT).
    07: bootstrap 요약을 같은 이름으로 다시 쓰면서 이전 것을 보존하지 않는 것.
    """
    out = []
    if re.search(r':\s*>\s*"\$OUT"', text) and not re.search(r'OUT=[^\n]*\$\(date', text):
        out.append(f"{name}: 고정 이름 출력 파일을 실행마다 비운다 (: > \"$OUT\")")
    if re.search(r'>\s*"\$OUT/bootstrap_\$\{MODE\}\.txt"', text) and ".prev_" not in text:
        out.append(f"{name}: bootstrap 요약을 덮어쓰며 이전 것을 보존하지 않는다")
    return out


_CELL = re.compile(r"^\|\s*(?P<name>[^|]+?)\s*\|\s*(?P<part>[^|]+?)\s*\|\s*"
                   r"(?P<rmse>[-+]\d+\.\d+)[^|]*\|\s*(?P<drug>[-+]\d+\.\d+)")


def table_cells(md_text: str) -> dict[tuple[str, str], tuple[float, float]]:
    """28 형식 요약 표에서 (방향, 부분) -> (RMSE Δ, drug_r Δ)."""
    cells = {}
    for line in md_text.splitlines():
        if m := _CELL.match(line):
            cells[(m["name"], m["part"])] = (float(m["rmse"]), float(m["drug"]))
    return cells


def summary_drift(summary: dict, raw: dict, tol: float = 5e-5) -> list[str]:
    """규칙 summary-from-raw: 요약 표의 칸이 원 출력과 다르면 그 칸을 보고한다.

    summary, raw: {(방향, 부분): (RMSE Δ, drug_r Δ)}. 원 출력에 없는 요약 행,
    요약에 없는 원 출력 행도 문제로 친다 -- 9/12 를 12/12 로 보이게 하는 것도,
    12/12 중 3개를 빠뜨리는 것도 같은 종류의 드리프트다.
    """
    out = []
    for k in sorted(set(summary) | set(raw)):
        if k not in raw:
            out.append(f"{k}: 요약에만 있고 원 출력에 없다")
        elif k not in summary:
            out.append(f"{k}: 원 출력에 있는데 요약에 없다")
        else:
            for lbl, s, r in zip(("RMSE", "drug_r"), summary[k], raw[k]):
                if abs(s - r) > tol:
                    out.append(f"{k} {lbl}: 요약 {s:+.4f} ≠ 원 출력 {r:+.4f}")
    return out


# ---------------------------------------------------------------------------
@dataclass
class Rule:
    rid: str
    what: str
    section: str          # 설계안 근거 절
    enforced_by: str      # 강제하는 검사. 빈 문자열이면 강제되지 않음
    cost: str = ""        # 위반했을 때 실제로 치른 값
    tags: list[str] = field(default_factory=list)


RULES = [
    Rule("axis-label", "두 파이프라인이 같은 라벨 컬럼을 쓴다", "§03·§09",
         "10_audit.py check 2 · 19:axis_mismatch", "트리 18시간 폐기"),
    Rule("axis-xs-measure",
         "cross-study 는 학습·테스트가 같은 컬럼으로 채점된다 "
         "(drevalpy 는 _curvecurator 를 학습셋에만 붙인다)", "§07",
         "15_crossstudy.sh preflight", "발견 즉시 수정(실행 전)"),
    Rule("gene-list", "모델이 읽는 유전자 목록 이름이 270개 목록을 가리킨다", "§05-1",
         "10_audit.py check 1 · 11_fix_hparams_genelist.py --check",
         "베이스라인 3회 무효"),
    Rule("expr-scale", "cross-study 쌍의 발현 스케일이 같다 (TPM vs log2)", "§03",
         "16_crossstudy_report.py scale_mismatch · 17 가드 · 19:scale_mismatch",
         "트리 GDSC 열 무효"),
    Rule("no-zero-features", "결측 피처를 0 벡터로 채우지 않는다", "§09",
         "06_prepare_stepc_data.py 기본 드롭 · 19:zero_vector_rows",
         "CTRPv2 쌍의 15.6%"),
    Rule("xs-overlap", "cross-study 채점에서 학습 쌍을 제거한다", "§07",
         "17_stepc_crossstudy.py (기본 제거) · 19:overlap_remaining",
         "'본 약물' RMSE 우위의 87%가 암기였다 — 제거 후 p=0.278 로 기각"),
    Rule("split-report", "LPO 단독 보고 금지, 3종 전부", "§05",
         "02_baselines.sh 기본 3 split"),
    Rule("naive-floor", "naive mean-effects floor 없이 주장하지 않는다", "§02",
         "02_baselines.sh / 15_crossstudy.sh 2-pass naive 우선"),
    Rule("decomposed-corr", "pooled 상관 금지, per-drug / per-cell 분해", "§05",
         "04·16·17 이 공통 fold_metrics 를 쓴다"),
    Rule("boot-unit", "재표본 단위를 지표에 맞춘다 (per-drug r → 약물 cluster)", "§06",
         "08_paired_bootstrap.py boot_clusters"),
    Rule("seed-spread", "seed 하나의 좁은 구간으로 우위를 주장하지 않는다", "§06",
         "08_paired_bootstrap.py 3단계 판정"),
    Rule("sig-loss", "유의한 열세를 '차이 없음'으로 보고하지 않는다", "§06",
         "08_paired_bootstrap.py '유의하게 열세' 분기"),
    Rule("rc-not-proof", "rc=0 을 실험이 올바르다는 근거로 쓰지 않는다", "§09",
         "10_audit.py 전체 (저장 산출물에서 역추적)"),
    Rule("tool-managed-files",
         "도구가 관리하는 파일은 사용 시점의 상태를 본다", "§05-1",
         "10_audit.py check 1 (데이터 파일이 아니라 이름을 본다)"),
    Rule("naive-identities", "naive 근사 항등식 2개가 성립한다", "§07",
         "19:naive_identity_violations"),
    Rule("conformal-unit", "보정/평가 분할이 그룹 단위로 분리된다", "§07",
         "18_conformal.py group_split · 19:groups_disjoint"),
    Rule("watch-state",
         "완료 감시는 사건(커밋 메시지)이 아니라 상태(발행된 결과 파일)를 본다",
         "§05-2", "watch_state.sh (유일한 watcher)",
         "xs-04/05 결과를 12시간 늦게 확인"),
    Rule("identity-approx",
         "naive 항등식은 근사다 — 균형 설계에서만 정확히 성립한다",
         "§07", "19:naive_identity_violations (tol 2e-3, 근거는 docstring)",
         "0.0010 차이를 위반으로 읽어 행 집합을 의심했다 — 행 수는 동일했다"),
    Rule("xs-reimpl",
         "drevalpy 를 재구현한 경로는 drevalpy 와 행 집합이 일치해야 한다", "§07",
         "25_xs_agreement.py (LPO 양방향 PASS)",
         "17 겹침 결함의 구조적 원인이었다. 2026-12-09 에 닫혔다 — 두 방향 모두 "
         "B\\A 0 이고 A\\B 가 전부 17 의 status 로 설명된다 "
         "(136,353 = 64,289+72,064 · 107,448 = 35,383+72,065)"),
    Rule("xs-model-rows",
         "한 보고서 안에서 모델끼리 비교할 때는 같은 행에서 채점한 "
         "값이어야 한다", "§07",
         "16 의 1차 통과(pair_set/restrict) · 19:restrict",
         "16 이 트리(230,460~231,377행)와 naive(236,326행)를 나란히 놓고 "
         "'floor 아래'를 판정했다. 교집합으로 좁혀 다시 재니 정방향 "
         "-1.69% -> -1.63% 로 결론은 유지됐다 — 틀린 비교였지만 "
         "결론을 바꾸지는 않았다 (25_xs_agreement.py 가 드러냈다)"),
    Rule("xs-local-floor",
         "cross-study 점수는 전이된 floor 뿐 아니라 목표 연구에서 직접 적합한 "
         "floor 와도, 같은 행에서 비교해야 한다", "§07",
         "16·17 의 local_floor 가드(구현은 16) · 19:local_floor_missing",
         "Δ 지표가 부호까지 뒤집혀 NaiveCellLineMean 이 "
         "'연구가 바뀌어 좋아졌다'로 읽혔다 (GDSC1→GDSC2, Δfull −0.0426)"),
    Rule("raw-preserved",
         "원 출력과 요약을 다음 실행이 덮어쓰지 않는다", "§05-2",
         "26 은 실행별 파일 · 07 은 이전 요약을 .prev_* 로 보존 · 19:no_clobber",
         "26 이 boot_vslocal_full.txt 를 비우고 다시 써 LPO·LCO 9개 원 출력이 "
         "사라졌고, 07 의 30 seed 실행이 10 seed 요약(+0.0000, p=0.929)을 덮어써 "
         "논문의 핵심 수치가 1차 출처 없는 값으로 판정됐다 (둘 다 2026-12-11 복원)"),
    Rule("summary-from-raw",
         "결과 요약 표의 수치는 원 출력에서 생성하고, 원 출력과 대조한다", "§05-2",
         "28_boot_summary.py · 19:summary_drift (--drift <요약.md> <원 출력...>)",
         "손으로 옮긴 stepc_boot_vslocal.md 의 세 칸이 원 출력과 달랐다 "
         "(drug_r −0.1379 → −0.1327, RMSE +0.0317 → +0.0313, '—' → +0.0876)"),
]

#: 강제되지 않는 규칙의 허용 개수. 줄이는 방향으로만 바꾼다.
#: 2026-12-09 하루에 세 번 움직였고 모두 같은 자리로 돌아왔다.
#: xs-local-floor 등록(1->2) -> 16 이 그 열을 내면서 강제(2->1) ->
#: 25_xs_agreement.py 가 xs-model-rows 를 드러내 등록(1->2) -> 16 이
#: 교집합으로 좁히게 되면서 강제(2->1). 마지막으로 25_xs_agreement.py 가
#: xs-reimpl 을 닫아 1->0 이 됐다. 이제 모든 규칙이 자신을 강제하는 검사를
#: 이름으로 지목한다. 0 은 되돌아갈 자리이고, 올리려면 이유를 여기 남긴다.
PROTOCOL_BASELINE = 0


def coverage() -> tuple[list[Rule], list[Rule]]:
    unenforced = [r for r in RULES if not r.enforced_by.strip()]
    return RULES, unenforced


def self_test() -> int:
    ok = []

    def chk(name, cond, extra=""):
        ok.append(bool(cond))
        print(f"{'PASS' if cond else 'FAIL'}  {name}  {extra}")

    chk("scale_mismatch TPM↔log2", scale_mismatch("CTRPv2", "GDSC2"))
    chk("scale_mismatch TPM↔TPM", not scale_mismatch("CTRPv2", "CCLE"))
    chk("scale_mismatch log2↔log2", not scale_mismatch("GDSC2", "GDSC1"))
    chk("scale_mismatch 대칭", scale_mismatch("GDSC2", "CTRPv2"))

    X = np.array([[1.0, 0.0], [0.0, 0.0], [0.0, 2.0], [0.0, 0.0]])
    chk("zero_vector_rows", list(zero_vector_rows(X)) == [1, 3],
        str(list(zero_vector_rows(X))))
    chk("zero_vector_rows 없을 때", len(zero_vector_rows(np.ones((3, 2)))) == 0)

    tp = {("c1", "d1"), ("c2", "d2")}
    chk("overlap_remaining 검출", overlap_remaining(tp, {("c1", "d1"), ("c9", "d9")})
        == {("c1", "d1")})
    chk("overlap_remaining 깨끗", overlap_remaining(tp, {("c9", "d9")}) == set())

    chk("axis_mismatch 다름", axis_mismatch("AUC", "AUC_curvecurator"))
    chk("axis_mismatch 같음", not axis_mismatch("AUC_curvecurator", "AUC_curvecurator"))
    chk("axis_mismatch None", axis_mismatch(None, "AUC"))

    keys = np.array([1, 1, 2, 2, 3, 3])
    a = np.array([True, True, False, False, False, False])
    chk("groups_disjoint 분리", groups_disjoint(keys, a, ~a))
    bad = np.array([True, False, True, False, True, False])
    chk("groups_disjoint 누출 검출", not groups_disjoint(keys, bad, ~bad))

    good = [{"model": "NaiveMeanEffectsPredictor", "drug_r": 0.3666, "cell_r": 0.7815},
            {"model": "NaiveCellLineMeanPredictor", "drug_r": 0.3666, "cell_r": float("nan")},
            {"model": "NaiveDrugMeanPredictor", "drug_r": float("nan"), "cell_r": 0.7815}]
    chk("naive 항등식 통과 (실측값)", naive_identity_violations(good) == [])
    near = [dict(r) for r in good]
    near[1]["drug_r"] = 0.3676          # 실측 GDSC1 수준의 0.0010 차이
    chk("naive 근사 항등식: 0.0010 차이는 통과",
        naive_identity_violations(near) == [], str(naive_identity_violations(near)))
    broke = [dict(r) for r in good]
    broke[1]["drug_r"] = 0.41
    chk("naive 항등식 위반 검출", len(naive_identity_violations(broke)) == 1,
        str(naive_identity_violations(broke)))
    chk("naive 항등식 nan 양쪽은 통과",
        naive_identity_violations(
            [{"model": "NaiveMeanEffectsPredictor", "drug_r": float("nan")},
             {"model": "NaiveCellLineMeanPredictor", "drug_r": float("nan")}]) == [])

    # 16 의 상수와 어긋나면 그것 자체가 이 파일이 막으려는 사고다
    m16 = load_sibling("16_crossstudy_report.py", "xs16")
    if m16 is not None and hasattr(m16, "TPM_DATASETS"):
        chk("16 의 TPM_DATASETS 와 일치", m16.TPM_DATASETS == TPM_DATASETS,
            f"16={sorted(m16.TPM_DATASETS)}")
        chk("16 이 local_floor 를 계산한다",
            hasattr(m16, "local_floor_preds") and hasattr(m16, "LOCAL_FLOOR_FOLDS"))
        # 가드 구현은 16 에만 둔다. 여기 사본을 만들면 갈라지므로 16 것을 시험한다.
        lfm = getattr(m16, "local_floor_missing", None)
        chk("16 이 local_floor_missing 를 제공한다", callable(lfm))
        if callable(lfm):
            r16 = [{"scope": "cross", "split": "LPO", "train": "GDSC2",
                    "model": "RF", "test": "GDSC1"},
                   {"scope": "local_floor", "split": "LPO", "train": "GDSC2",
                    "model": "RF", "test": "GDSC1"}]
            chk("16 모양: 짝이 맞으면 통과", lfm(r16) == [])
            chk("16 모양: 빠지면 검출", len(lfm(r16[:1])) == 1, str(lfm(r16[:1])))
            chk("16 모양: 다른 test 는 짝이 아니다",
                len(lfm(r16[:1] + [dict(r16[1], test="CCLE")])) == 1)
            # 17 은 테이블 모양이 달라 key/field 가 다르다. 둘 다 시험한다 --
            # 한쪽만 막히면 규칙이 절반만 강제된다.
            r17 = [{"which": "model", "test": "GDSC1", "basis": "full"},
                   {"which": "local_floor", "test": "GDSC1", "basis": "full"}]
            kw = dict(key=("test", "basis"), field="which", cross="model")
            chk("17 모양: 짝이 맞으면 통과", lfm(r17, **kw) == [])
            chk("17 모양: 빠지면 검출", len(lfm(r17[:1], **kw)) == 1)
            chk("17 모양: 다른 basis 는 짝이 아니다",
                len(lfm(r17[:1] + [dict(r17[1], basis="drug:seen")], **kw)) == 1)
        # 모델 간 행 집합을 맞추는 1차 통과가 살아 있는지. 사라지면 다시
        # 다른 모집단끼리 비교하게 된다 (규칙 xs-model-rows).
        ps, rs = getattr(m16, "pair_set", None), getattr(m16, "restrict", None)
        chk("16 이 pair_set/restrict 를 제공한다", callable(ps) and callable(rs))
        if callable(ps) and callable(rs):
            import pandas as _pd
            df_a = _pd.DataFrame({"cell_line_name": ["c1", "c2", "c3"],
                                  "pubchem_id": ["d1", "d2", "d3"],
                                  "response": [1.0, 2.0, 3.0],
                                  "predictions": [1.0, 2.0, 3.0]})
            df_b = df_a.iloc[:2]
            common = ps(df_a) & ps(df_b)
            chk("pair_set 교집합", common == {("c1", "d1"), ("c2", "d2")})
            chk("restrict 가 공통 행만 남긴다", len(rs(df_a, common)) == 2)
            chk("restrict(None) 은 그대로", len(rs(df_a, None)) == 3)
            chk("restrict 는 순서를 지킨다",
                list(rs(df_a, common)["pubchem_id"]) == ["d1", "d2"])
        src25 = (Path(__file__).parent / "25_xs_agreement.py")
        chk("25 가 교차 구현 합의를 검사한다",
            src25.is_file() and "drevalpy_pairs" in src25.read_text()
            and "local_floor" not in src25.read_text().split("def main")[0])
        src17 = (Path(__file__).parent / "17_stepc_crossstudy.py")
        chk("17 도 local_floor 가드를 쓴다",
            src17.is_file() and "local_floor_missing" in src17.read_text()
            and "local_floor_preds" in src17.read_text())
    else:
        print("SKIP  16 의 TPM_DATASETS 비교 (import 불가)")

    # raw-preserved
    chk("no_clobber: 고정 이름을 비우면 잡는다",
        no_clobber("x", 'OUT="results/a.txt"\n: > "$OUT"\n') != [])
    chk("no_clobber: 실행별 파일이면 통과",
        no_clobber("x", 'OUT="results/a_$(date +%s).txt"\n') == [])
    chk("no_clobber: 요약 덮어쓰기를 잡는다",
        no_clobber("x", 'python 08 > "$OUT/bootstrap_${MODE}.txt"\n') != [])
    chk("no_clobber: .prev_ 로 보존하면 통과",
        no_clobber("x", 'mv a b.prev_1\npython 08 > "$OUT/bootstrap_${MODE}.txt"\n') == [])
    here = Path(__file__).parent
    for sh in ("26_boot_vslocal.sh", "07_multiseed_stepc.sh"):
        p = here / sh
        chk(f"{sh} 가 raw-preserved 를 지킨다",
            p.is_file() and no_clobber(sh, p.read_text()) == [])
    # summary-from-raw
    md = ("| 방향 · split | 부분 | RMSE | drug_r |\n|---|---|---|---|\n"
          "| A LPO → B | full | +0.0771 (sd 0.0005) | -0.1327 (sd 0.0050) |\n")
    cells = table_cells(md)
    chk("table_cells 가 표 칸을 읽는다", cells == {("A LPO → B", "full"): (0.0771, -0.1327)})
    chk("summary_drift: 같으면 통과",
        summary_drift(cells, {("A LPO → B", "full"): (0.0771, -0.1327)}) == [])
    chk("summary_drift: 옮겨 적기 오류를 잡는다",
        len(summary_drift(cells, {("A LPO → B", "full"): (0.0771, -0.1379)})) == 1)
    chk("summary_drift: 요약에서 빠진 행을 잡는다",
        len(summary_drift(cells, {("A LPO → B", "full"): (0.0771, -0.1327),
                                  ("A LPO → B", "본 약물"): (0.0313, -0.0049)})) == 1)
    chk("28 이 원 출력에서 요약을 생성한다",
        (here / "28_boot_summary.py").is_file()
        and "def parse" in (here / "28_boot_summary.py").read_text())

    print()
    print(f"{sum(ok)}/{len(ok)} 통과")
    return 0 if all(ok) else 1


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--run", type=Path, help="drevalpy run dir (검사 일부가 요구)")
    ap.add_argument("--train-data", type=Path, help="data/processed/<DS>")
    ap.add_argument("--json", type=Path)
    ap.add_argument("--drift", type=Path, nargs="+", metavar=("SUMMARY_MD", "RAW"),
                    help="28 형식 요약 표와 08 원 출력들을 대조한다 (규칙 summary-from-raw)")
    args = ap.parse_args()

    if args.self_test:
        return self_test()

    rules, unenforced = coverage()
    print("=" * 78)
    print(f"프로토콜 규칙 {len(rules)}개 · 강제됨 {len(rules) - len(unenforced)}개 · "
          f"강제 안 됨 {len(unenforced)}개 (허용 {PROTOCOL_BASELINE})")
    print("=" * 78)
    for r in rules:
        mark = "○" if r.enforced_by.strip() else "●"
        print(f" {mark} {r.rid:20s} {r.what}")
        if r.enforced_by.strip():
            print(f"   {'':20s} ↳ {r.enforced_by}")
        else:
            print(f"   {'':20s} ↳ 강제되는 검사 없음" + (f" · 비용: {r.cost}" if r.cost else ""))
    print()

    problems: list[str] = []

    if args.train_data:
        man_p = args.train_data / "manifest.json"
        if man_p.is_file():
            man = json.loads(man_p.read_text())
            print(f"[{args.train_data.name}] label={man.get('label')} "
                  f"genes={man.get('gene_list')} "
                  f"featureless={man.get('featureless_drugs')} "
                  f"dropped={man.get('featureless_dropped')}")
            if man.get("gene_list") == "landmark_genes":
                problems.append(f"{args.train_data.name}: gene_list 가 toy 13개 파일을 가리킨다")
            if man.get("featureless_drugs") and not man.get("featureless_dropped"):
                problems.append(f"{args.train_data.name}: 0 벡터 약물 "
                                f"{man['featureless_drugs']}개가 남아 있다")
        dz = args.train_data / "drug_feat.npz"
        if dz.is_file():
            z = np.load(dz, allow_pickle=True)
            bad = zero_vector_rows(z["X"])
            print(f"[{args.train_data.name}] drug_feat 0 벡터 {len(bad)}개")
            if len(bad):
                problems.append(f"{args.train_data.name}: drug_feat 에 0 벡터 {len(bad)}개")

    if args.run:
        mode_dirs = [p for p in args.run.rglob("*") if p.is_dir() and p.name in {"LPO", "LCO", "LDO"}]
        for md in mode_dirs:
            train = md.parent.name
            tests = set()
            for mdl in md.iterdir():
                xs = mdl / "cross_study"
                if xs.is_dir():
                    for f in xs.glob("cross_study_*_split_*.csv"):
                        tests.add(f.name.split("cross_study_")[1].rsplit("_split_", 1)[0])
            for t in sorted(tests):
                if scale_mismatch(train, t):
                    problems.append(f"{train}/{md.name} → {t}: 발현 스케일 불일치 "
                                    f"(특징 사용 모델의 열은 무효)")
                else:
                    print(f"[{train}/{md.name} → {t}] 스케일 호환 OK")

    if args.drift:
        if len(args.drift) < 2:
            problems.append("--drift 는 요약 표 하나와 원 출력 하나 이상이 필요하다")
        else:
            m28 = load_sibling("28_boot_summary.py", "boot_summary_28")
            if m28 is None:
                problems.append("--drift: 28_boot_summary.py 를 불러올 수 없다")
            else:
                blocks = {}
                for f in args.drift[1:]:
                    blocks.update(m28.parse(f)[0])
                raw = {m28.label(d)[:2]: (float(b["RMSE"]["mean"]), float(b["drug_r"]["mean"]))
                       for d, b in blocks.items()}
                summ = table_cells(args.drift[0].read_text(encoding="utf-8"))
                drift = summary_drift(summ, raw)
                print(f"[drift] {args.drift[0].name}: 요약 {len(summ)}행 · 원 출력 {len(raw)}행 · "
                      f"불일치 {len(drift)}")
                problems += [f"drift: {d}" for d in drift]

    print()
    if len(unenforced) > PROTOCOL_BASELINE:
        problems.append(f"강제되지 않는 규칙이 {len(unenforced)}개로 허용치 "
                        f"{PROTOCOL_BASELINE}개를 넘었다. 산문만 추가하지 말고 "
                        f"검사를 붙이거나 PROTOCOL_BASELINE 을 의도적으로 올려라.")
    if problems:
        print("FAIL")
        for p in problems:
            print(f"  - {p}")
    else:
        print("PASS — 위반 없음")

    if args.json:
        args.json.write_text(json.dumps(
            {"n_rules": len(rules), "n_unenforced": len(unenforced),
             "baseline": PROTOCOL_BASELINE,
             "unenforced": [r.rid for r in unenforced],
             "problems": problems}, indent=2, ensure_ascii=False), encoding="utf-8")
    return 1 if problems else 0


if __name__ == "__main__":
    raise SystemExit(main())
