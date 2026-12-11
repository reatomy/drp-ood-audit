#!/usr/bin/env python
"""
Point drevalpy's models at a usable gene list, permanently.

    11_fix_hparams_genelist.py [--check] [--revert] [--list NAME]

Queueable, idempotent:
    script: 11_fix_hparams_genelist.py

WHY THE EARLIER FIX COULD NOT WORK. 09_fix_gene_list.sh rewrote
meta/gene_lists/landmark_genes.csv. That file is DATA: drevalpy re-downloads
the whole meta directory on essentially every dataset load --

    # loader.py
    if not os.path.exists(meta_path) or _landmark_genes_is_toy(path_data):
        download_dataset("meta", path_data, redownload=True)

-- and both published archives ship a 13-gene landmark_genes.csv (Zenodo for
the real datasets, nf-core test-datasets for TOY). So the guard sees a toy
list, re-downloads, receives the same toy list, and the condition stays true
forever. Any local edit to that file is reverted at the start of the next run.
Every baseline this project has run so far trained on 13 of 17,737 expression
columns because of it.

WHAT THIS DOES INSTEAD. The models name their gene list in
drevalpy/models/*/hyperparameters.yaml, which lives in site-packages and is
never re-downloaded. Rewriting the NAME there survives. landmark_genes_reduced
ships in the same archives at 270 genes, contains all 13 toy genes, and is
present in GDSC2's expression matrix 270/270.

Originals are kept as hyperparameters.yaml.orig and --revert restores them.
"""
from __future__ import annotations

import argparse
import datetime
import os
import re
import shutil
import sys
from pathlib import Path

OLD = "landmark_genes"
DEFAULT_NEW = "landmark_genes_reduced"
# \b does not match between "genes" and "_", so this never matches inside
# landmark_genes_reduced or landmark_genes_proteomics. Verified below.
PATTERN = re.compile(rf"\b{OLD}\b")


def find_yamls(root: Path) -> list[Path]:
    return sorted(root.glob("models/*/hyperparameters.yaml"))


def drevalpy_root() -> Path:
    try:
        import drevalpy
    except ImportError:
        sys.exit("drevalpy 를 import 할 수 없다. env_eval.sh 를 source 했는지 확인하라.")
    return Path(drevalpy.__file__).parent


def gene_count(data_root: Path, name: str) -> int | None:
    p = data_root / "meta" / "gene_lists" / f"{name}.csv"
    if not p.is_file():
        return None
    return sum(1 for _ in p.open()) - 1


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true", help="보고만 하고 고치지 않는다")
    ap.add_argument("--revert", action="store_true", help="원본으로 되돌린다")
    ap.add_argument("--list", default=DEFAULT_NEW, help=f"사용할 목록 이름 (기본 {DEFAULT_NEW})")
    args = ap.parse_args()

    # Sanity: the regex must not touch names that merely start with the old one.
    assert PATTERN.sub("X", "landmark_genes_reduced") == "landmark_genes_reduced"
    assert PATTERN.sub("X", "- landmark_genes") == "- X"

    root = drevalpy_root()
    data_root = Path(os.environ.get("DRP_ROOT", str(Path.home() / "drp"))) / "data" / "drevalpy"
    yamls = find_yamls(root)
    print(f"drevalpy  : {root}")
    print(f"대상 yaml : {len(yamls)}개")

    n_new = gene_count(data_root, args.list)
    n_old = gene_count(data_root, OLD)
    print(f"{OLD:28s}: {n_old}개" + ("  ← toy, 매 실행마다 복원된다" if n_old == 13 else ""))
    print(f"{args.list:28s}: {n_new}개")
    if not args.revert:
        if n_new is None:
            sys.exit(f"FATAL: {args.list}.csv 가 없다")
        if n_new <= 13:
            sys.exit(f"FATAL: {args.list} 가 {n_new}개뿐이다 — 대체 의미가 없다")

    print()
    changed = 0
    for y in yamls:
        orig = y.with_suffix(".yaml.orig")
        text = y.read_text()

        if args.revert:
            if orig.is_file():
                shutil.copyfile(orig, y)
                print(f"  되돌림  {y.relative_to(root)}")
                changed += 1
            continue

        hits = len(PATTERN.findall(text))
        if not hits:
            if args.list in text:
                print(f"  이미 적용  {y.relative_to(root)}")
            continue
        if args.check:
            print(f"  [미적용] {y.relative_to(root)}  ({hits}곳)")
            changed += 1
            continue
        if not orig.is_file():
            shutil.copyfile(y, orig)
        y.write_text(PATTERN.sub(args.list, text))
        print(f"  수정  {y.relative_to(root)}  ({hits}곳)")
        changed += 1

    if args.check:
        if changed:
            print(f"\n상태: 미적용 — {changed}개 파일이 아직 {OLD} 를 가리킨다")
            return 1
        print("\n상태: 정상")
        return 0

    if args.revert:
        print(f"\n{changed}개 파일을 원본으로 되돌렸다")
        return 0

    # Record it where someone will trip over it.
    note = root / "models" / "GENE_LIST_PATCH.md"
    note.write_text(f"""# hyperparameters.yaml 유전자 목록 교체

- 교체 시각: {datetime.datetime.now().astimezone().isoformat()}
- 교체 주체: 11_fix_hparams_genelist.py
- 변경: `{OLD}` -> `{args.list}` ({n_old}개 -> {n_new}개)
- 대상: models/*/hyperparameters.yaml {changed}개 파일
- 원본: 같은 디렉터리의 hyperparameters.yaml.orig

## 이유

meta/gene_lists/{OLD}.csv 가 배포본에서 13개(TOY)다. drevalpy 는 이를 감지해
meta 를 재다운로드하지만 받아오는 파일이 같아서 가드가 영원히 성공하지 못하고,
결과적으로 **데이터 파일을 고치는 방식은 매 실행 시작 시 되돌려진다.**
모델이 목록을 이름으로 참조하므로, site-packages 의 yaml 에서 이름을 바꾸는 것이
유일하게 유지되는 수정이다.

## 되돌리기

    python 11_fix_hparams_genelist.py --revert

## 주의

drevalpy 를 재설치하거나 업그레이드하면 이 수정이 사라진다. 그 뒤에는 다시 실행할 것.
""")
    print(f"\n{changed}개 파일 수정. 기록: {note}")
    print("주의: drevalpy 재설치/업그레이드 시 사라진다. 그때는 다시 실행하라.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
