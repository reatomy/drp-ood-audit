#!/usr/bin/env python
"""교차 구현 합의 검사 — 규칙 xs-reimpl.

왜 이것이 있나. cross-study 를 채점하는 경로가 둘이다 — drevalpy(15·16)와
Step C 재구현(17). 둘이 "같은 쌍을 채점한다"고 믿고 수치를 나란히 읽었는데,
실제로는 한쪽은 학습 쌍 겹침을 빼고 한쪽은 빼지 않았다. drevalpy 는 GDSC2
cross-study 를 234,436 중 202,530 행으로 줄였고 17 은 GDSC1 을 316,506 중
252,217 행으로 줄였다. 행 수만 나란히 놓아도 즉시 드러났을 차이다.

이 검사가 묻는 것은 "행 수가 같은가"가 아니다. 그것은 틀린 질문이다 —
17 은 피처가 없는 약물을 의도적으로 버리고 학습 쌍 겹침도 의도적으로 뺀다.
묻는 것은 **모든 차이가 선언된 이유로 설명되는가**다:

    drevalpy 가 채점한 쌍 A,  17 이 채점한 쌍 B
    B \\ A 는 비어 있어야 한다      (17 이 drevalpy 가 안 본 쌍을 채점하면 결함)
    A \\ B 의 모든 쌍은 17 의 status 에 이유가 적혀 있어야 한다

설명되지 않는 쌍이 하나라도 남으면 0 이 아닌 코드로 끝난다. 그것이 이 규칙을
산문에서 검사로 내리는 유일한 방법이다(§05-2).

17 은 --dump-pairs 로 후보 쌍 전부를 status 와 함께 내보낸다. status 가
'scored' 가 아닌 행은 그 자체가 선언된 이유다.
"""
from __future__ import annotations

import argparse
import os
import re
import sys
from pathlib import Path

import pandas as pd

CELL, DRUG = "cell_line_name", "pubchem_id"


def under_root(q: Path) -> Path:
    """jobd 는 자기 클론에서 돌기 때문에 상대 경로가 깨진다.

    17·24 가 같은 이유로 같은 보정을 한다. 이 함수가 없어서 agr-02 가
    'GDSC1/LPO 를 찾지 못했다'로 1초 만에 죽었다 — 경로가 없는 것을
    데이터가 없는 것으로 보고하는, 이 프로젝트에서 네 번째 같은 사고다.
    """
    if q.is_absolute():
        return q
    root = Path(os.environ.get("DRP_ROOT", str(Path.home() / "drp")))
    return (root / q) if (root / q).exists() else q
XS_RE = re.compile(r"^cross_study_(?P<test>.+)_split_(?P<split>\d+)\.csv$")


def drevalpy_pairs(run_dir: Path, train: str, mode: str, test: str) -> tuple[set, dict]:
    """drevalpy 가 채점한 (cell, drug) 쌍. 모델 간 행 집합이 같은지도 확인한다."""
    mode_dirs = [p for p in run_dir.rglob(mode)
                 if p.is_dir() and p.parent.name == train]
    if not mode_dirs:
        sys.exit(f"{run_dir} 에서 {train}/{mode} 를 찾지 못했다")
    per_model: dict[str, set] = {}
    for md in mode_dirs:
        for model_dir in sorted(p for p in md.iterdir() if p.is_dir()):
            xs = model_dir / "cross_study"
            if not xs.is_dir():
                continue
            acc: set = set()
            for f in sorted(xs.glob(f"cross_study_{test}_split_*.csv")):
                d = pd.read_csv(f, dtype={DRUG: str, CELL: str},
                                usecols=[CELL, DRUG, "response", "predictions"])
                d = d.dropna(subset=["response", "predictions"])
                acc |= set(zip(d[CELL], d[DRUG]))
            if acc:
                per_model[model_dir.name] = acc
    if not per_model:
        sys.exit(f"{train}/{mode} → {test} 의 cross_study 예측이 없다")
    sizes = {k: len(v) for k, v in per_model.items()}
    union = set().union(*per_model.values())
    return union, sizes


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--drevalpy-run", type=Path, required=True)
    ap.add_argument("--train", required=True, help="drevalpy 쪽 학습 데이터셋 이름")
    ap.add_argument("--mode", required=True, choices=["LPO", "LCO", "LDO"])
    ap.add_argument("--test", required=True)
    ap.add_argument("--stepc-pairs", type=Path, required=True,
                    help="17 --dump-pairs 가 쓴 CSV (cell, drug, status)")
    ap.add_argument("--cell-map", type=Path,
                    help="cellosaurus_id → cell_line_name 매핑 CSV. 17 은 "
                         "cellosaurus_id 로, drevalpy 는 cell_line_name 으로 "
                         "채점하므로 비교 전에 한쪽을 옮겨야 한다")
    ap.add_argument("--max-show", type=int, default=10)
    args = ap.parse_args()

    args.drevalpy_run = under_root(args.drevalpy_run)
    args.stepc_pairs = under_root(args.stepc_pairs)
    if args.cell_map is not None:
        args.cell_map = under_root(args.cell_map)
    for lbl, q in (("--drevalpy-run", args.drevalpy_run),
                   ("--stepc-pairs", args.stepc_pairs),
                   ("--cell-map", args.cell_map)):
        if q is not None and not q.exists():
            sys.exit(f"{lbl}: 경로가 없다 — {q}  (cwd={Path.cwd()}, "
                     f"DRP_ROOT={os.environ.get('DRP_ROOT', '(미설정)')})")

    A, sizes = drevalpy_pairs(args.drevalpy_run, args.train, args.mode, args.test)
    sp = pd.read_csv(args.stepc_pairs, dtype={DRUG: str, CELL: str})
    need = {CELL, DRUG, "status"} - set(sp.columns)
    if need:
        sys.exit(f"{args.stepc_pairs}: 컬럼 없음 {sorted(need)}")

    # 키 공간을 먼저 맞춘다. 이것을 하지 않으면 교집합이 0 이 되고,
    # 전부 "설명되지 않는 쌍"으로 보고된다 -- 진단명이 틀린 FAIL 이다.
    if args.cell_map is not None:
        cm = pd.read_csv(args.cell_map, dtype=str)
        need_cm = {"cellosaurus_id", "cell_line_name"} - set(cm.columns)
        if need_cm:
            sys.exit(f"{args.cell_map}: 컬럼 없음 {sorted(need_cm)}")
        mp = dict(zip(cm.cellosaurus_id, cm.cell_line_name))
        unmapped = sorted(set(sp[CELL]) - set(mp))
        if unmapped:
            print(f"  [warn] 매핑 없는 cellosaurus_id {len(unmapped)}개 "
                  f"(예: {unmapped[:3]})", file=sys.stderr)
        sp[CELL] = sp[CELL].map(mp).fillna(sp[CELL])

    scored = sp[sp.status == "scored"]
    B = set(zip(scored[CELL], scored[DRUG]))
    explained = {s: set(zip(g[CELL], g[DRUG]))
                 for s, g in sp[sp.status != "scored"].groupby("status")}

    print("=" * 78)
    print(f"교차 구현 합의 — {args.train}/{args.mode} → {args.test}")
    print("=" * 78)
    print(f"  drevalpy 채점 쌍 A : {len(A):,}")
    for k, v in sorted(sizes.items()):
        flag = "" if v == len(A) else "   ← 모델 간 불일치"
        print(f"      {k:32s} {v:>10,}{flag}")
    print(f"  17 채점 쌍 B       : {len(B):,}")
    print(f"  A ∩ B              : {len(A & B):,}")

    extra = B - A
    missing = A - B
    print(f"  B \\ A (17 만 채점) : {len(extra):,}   ← 0 이어야 한다")
    print(f"  A \\ B (17 이 버림) : {len(missing):,}   ← 전부 이유가 있어야 한다")

    print("\n  17 이 선언한 제외 이유:")
    for s, pairs in sorted(explained.items()):
        print(f"      {s:28s} {len(pairs):>10,}  (그중 A 안: {len(pairs & A):,})")

    unexplained = missing - set().union(*explained.values()) if explained else missing
    problems = []

    # 교집합이 0 이면 행 집합 불일치가 아니라 키 공간 불일치다. 두 진단은
    # 전혀 다른 수리로 이어지므로 섞어 보고하지 않는다.
    if A and B and not (A & B):
        print("\n  A 예시 :", sorted(A)[:3])
        print("  B 예시 :", sorted(B)[:3])
        print("\nFAIL  키 공간이 다르다 — 두 구현이 같은 쌍을 가리키는지 "
              "이름으로 확인할 수 없다. --cell-map 을 주라.")
        return 2
    if extra:
        problems.append(f"17 이 drevalpy 가 채점하지 않은 쌍 {len(extra):,}개를 채점했다")
        for p in sorted(extra)[:args.max_show]:
            print(f"      [B\\A] {p}")
    if unexplained:
        problems.append(f"이유 없이 빠진 쌍 {len(unexplained):,}개")
        for p in sorted(unexplained)[:args.max_show]:
            print(f"      [미설명] {p}")
    # drevalpy 모델 간 행 불일치는 *다른 규칙*이다 (xs-model-rows). 16 이
    # 교집합으로 좁혀 처리한다. 여기서 FAIL 로 섞으면 xs-reimpl 이 영원히
    # 닫히지 않는다 -- 한 검사가 두 규칙을 판정하면 둘 다 흐려진다.
    if len(set(sizes.values())) > 1:
        lo, hi = min(sizes.values()), max(sizes.values())
        print(f"  NOTE  drevalpy 모델 간 채점 행이 {lo:,}~{hi:,} 로 다르다 "
              f"(규칙 xs-model-rows). 16 이 교집합 {lo:,} 로 좁혀 비교한다 — "
              f"이 검사의 판정 대상은 아니다.")

    print()
    if problems:
        print("FAIL  " + " · ".join(problems))
        return 1
    print(f"PASS  모든 차이가 선언된 이유로 설명된다 "
          f"(A {len(A):,} → B {len(B):,}, 제외 {len(missing):,})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
