#!/usr/bin/env python
"""
학습 폭만 바꾼 입력을 만든다 — 평가 집단은 고정한 채 약물 수를 줄인다.

    23_subsample_drugs.py GDSC2_PRISM --target-drugs 500 \
        --keep-source GDSC2 --out-name GDSC2_PRISM_b500
    23_subsample_drugs.py GDSC2_PRISM --keep-source GDSC2 --only-kept \
        --out-name GDSC2_PRISM_b247

WHY. 조건부 f_theta 가 GDSC2_PRISM LDO (약물 1,377) 에서 무조건 버전을 유의하게
이겼으나 GDSC2_nz LDO (약물 246) 에서 사라졌다. 병합 가설은 세웠고 기각됐다
(22_merge_check.py: ens_sd 는 출처 탐지기가 아니고, 게이트가 양쪽 출처 안에서
유지된다). 남은 차이는 **모델이 무엇으로 학습됐는지**다 — 출처만 쪼개도 모델과
ens_sd 는 1,377 약물로 학습된 모델에서 나오고(GDSC2 출처 247 약물에서 −0.0025),
GDSC2_nz 는 246 으로 학습됐다(−0.0003). 거의 같은 약물, 반대 결과.

THE DESIGN POINT. 단순 부표집은 학습 폭과 평가 집단을 함께 바꾸므로 아무것도
가리지 못한다. 그래서 --keep-source 의 약물은 **전부 유지**하고 나머지만
부표집한다. 그러면 세 설정이 같은 평가 집단(GDSC2 출처 247 약물), 같은 라벨
스케일, 같은 약물 표현을 쓰고 **학습 폭 하나만** 달라진다:

    1,377 (원본) → 500 → 247 (keep-source 만)

22_merge_check.py 의 "GDSC2 출처만" 행을 세 설정에서 비교하면 용량-반응이 된다.
단조면 학습 폭 가설이 확인되고, 승부처 3 의 결론이 "작동하지 않는다"에서
"넓은 약물 집합을 요구한다"로 바뀐다 — 음성이 아니라 조건부 양성이다.

부표집은 seed 로 결정적이고, manifest 에 무엇을 어떻게 줄였는지 기록한다.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("dataset", help="data/processed 아래의 기존 입력 이름")
    ap.add_argument("--out-name", required=True)
    ap.add_argument("--target-drugs", type=int, default=0,
                    help="목표 총 약물 수 (0 이면 --only-kept 와 함께 써야 한다)")
    ap.add_argument("--keep-source", default=None,
                    help="pairs 의 dataset 컬럼 값 — 이 출처 약물은 전부 유지한다")
    ap.add_argument("--only-kept", action="store_true",
                    help="--keep-source 약물만 남긴다 (가장 좁은 설정)")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--processed-root", default=None)
    args = ap.parse_args()

    root = Path(os.environ.get("DRP_ROOT", str(Path.home() / "drp")))
    proot = Path(args.processed_root) if args.processed_root else root / "data" / "processed"
    src = proot / args.dataset
    out = proot / args.out_name
    if not (src / "manifest.json").is_file():
        sys.exit(f"입력 없음: {src}/manifest.json")
    if not args.only_kept and args.target_drugs <= 0:
        sys.exit("--target-drugs 또는 --only-kept 중 하나는 필요하다")

    man = json.loads((src / "manifest.json").read_text())
    pairs = pd.read_parquet(src / "pairs.parquet")
    dz = np.load(src / "drug_feat.npz", allow_pickle=True)
    drug_ids = [str(x) for x in dz["ids"]]
    print(f"원본     : {args.dataset} · 쌍 {len(pairs):,} · 약물 {len(drug_ids)}")

    src_col = next((c for c in ("dataset", "source", "study") if c in pairs.columns), None)
    keep: list[str] = []
    if args.keep_source:
        if src_col is None:
            sys.exit("--keep-source 를 쓰려면 pairs 에 dataset/source/study 컬럼이 있어야 한다")
        per = (pairs.groupby("drug_id")[src_col]
               .agg(lambda v: v.mode().iat[0]).astype(str).to_dict())
        keep = [d for d in drug_ids if str(per.get(d, "")) == args.keep_source]
        print(f"유지     : {args.keep_source} 출처 약물 {len(keep)}개 (전부)")
        if not keep:
            sys.exit(f"'{args.keep_source}' 출처 약물이 없다 — "
                     f"값: {sorted(set(per.values()))[:6]}")

    rest = [d for d in drug_ids if d not in set(keep)]
    if args.only_kept:
        chosen = list(keep)
        print(f"부표집   : 없음 (--only-kept) → 약물 {len(chosen)}개")
    else:
        need = args.target_drugs - len(keep)
        if need < 0:
            sys.exit(f"--target-drugs {args.target_drugs} 가 유지 약물 {len(keep)}개보다 작다")
        rng = np.random.default_rng(args.seed)
        pick = rng.choice(len(rest), size=min(need, len(rest)), replace=False)
        chosen = list(keep) + [rest[i] for i in sorted(pick.tolist())]
        print(f"부표집   : 나머지 {len(rest)}개 중 {len(pick)}개 (seed {args.seed}) "
              f"→ 약물 {len(chosen)}개")

    chosen_set = set(chosen)
    mask = np.array([d in chosen_set for d in drug_ids])
    sub = pairs[pairs["drug_id"].astype(str).isin(chosen_set)].copy()
    if sub.empty:
        sys.exit("남은 쌍이 없다")

    out.mkdir(parents=True, exist_ok=True)
    sub.to_parquet(out / "pairs.parquet", index=False)
    # 세포주 피처는 그대로 둔다 — 학습 폭만 바꾸는 실험이다
    for f in ("cell_feat.npz",):
        (out / f).write_bytes((src / f).read_bytes())
    np.savez_compressed(
        out / "drug_feat.npz",
        X=dz["X"][mask].astype(np.float32),
        ids=np.array([d for d, m in zip(drug_ids, mask) if m], dtype=object),
        **({"smiles": np.array([s for s, m in zip(
            [str(x) for x in dz["smiles"]], mask) if m], dtype=object)}
           if "smiles" in dz.files else {}))

    new = dict(man)
    new.update({
        "out_name": args.out_name,
        "n_pairs": int(len(sub)),
        "n_drugs": int(mask.sum()),
        "subsampled_from": man.get("out_name") or man.get("dataset"),
        "subsample_seed": args.seed,
        "subsample_keep_source": args.keep_source,
        "subsample_only_kept": bool(args.only_kept),
        "subsample_target_drugs": int(args.target_drugs) if not args.only_kept else None,
    })
    if src_col:
        new["subsample_source_counts"] = {
            str(k): int(v) for k, v in sub[src_col].value_counts().items()}
    (out / "manifest.json").write_text(json.dumps(new, indent=2, ensure_ascii=False))

    print(f"\nwrote {out}/")
    print(json.dumps(new, indent=2, ensure_ascii=False))
    print(f"\n다음: 07_multiseed_stepc.sh {args.out_name} LDO 30 --scaffold-ldo")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
