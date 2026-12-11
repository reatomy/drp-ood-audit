#!/usr/bin/env python3
"""학습 행 예측을 체크포인트에서 복원한다.

왜 03 을 고치지 않는가: 03 은 §05·§06 의 모든 수치가 나온 스크립트다.
출력을 바꾸면 기존 결과와의 비교 가능성을 다시 확인해야 하고, 재학습도
필요해진다. 반면 필요한 것은 전부 이미 디스크에 있다 —
  * meanfx_<MODE>_seed<N>.pt   : state_dict + mean_effects(mu,a,b,lam)
  * meanfx_<MODE>_seed<N>.json : config (split 을 결정론적으로 재현할 전부)
split 은 seed 로 결정론적이므로 학습 행 집합을 그대로 되살릴 수 있다.

출력은 preds_*.npz 와 같은 모양(y/naive/model/cell/drug)이어서
08_paired_bootstrap.py 와 18_conformal.py 가 수정 없이 받는다.

가드 둘 (조용한 실패를 막는다):
  1. 재유도한 test 행 수·라벨이 저장된 preds_*.npz 와 일치해야 한다.
     어긋나면 split 재현이 깨진 것이므로 rc=1 로 멈춘다.
  2. state_dict 는 strict=True 로 싣는다.
"""
from __future__ import annotations

import argparse
import json
import os
import re
import sys
from pathlib import Path

import numpy as np
import torch

sys.path.insert(0, str(Path(__file__).resolve().parent))
import importlib

m03 = importlib.import_module("03_train_meanfx")


def under_root(p: Path) -> Path:
    """jobd 는 자기 클론에서 돌기 때문에 상대 경로가 깨진다."""
    if p.is_absolute():
        return p
    root = Path(os.environ.get("DRP_ROOT", str(Path.home() / "drp")))
    return (root / p) if (root / p).exists() else p


def rebuild_split(ds, cfg: dict, mode: str, seed: int):
    """03 의 split_key 규칙을 그대로 복제한다 (scaffold LDO 포함)."""
    split_key = ds.drug
    if mode == "LDO" and bool(cfg.get("scaffold_ldo", False)):
        if ds.smiles is None:
            raise SystemExit("scaffold_ldo=True 인데 drug npz 에 smiles 가 없다")
        split_key = m03.scaffold_groups(ds.smiles)[ds.drug]
    return m03.make_split(ds.cell, split_key, mode, seed)


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("dir", type=Path, help="03 의 --out 디렉터리")
    p.add_argument("--mode", default="LDO", choices=["LPO", "LCO", "LDO"])
    p.add_argument("--seeds", default="", help="예: 0-9 또는 0,1,2 (비우면 자동 탐색)")
    p.add_argument("--batch-size", type=int, default=65536)
    args = p.parse_args()

    d = under_root(args.dir)
    if not d.is_dir():
        raise SystemExit(f"디렉터리 없음: {d}")

    if args.seeds:
        seeds: list[int] = []
        for part in args.seeds.split(","):
            if "-" in part:
                lo, hi = part.split("-")
                seeds += list(range(int(lo), int(hi) + 1))
            else:
                seeds.append(int(part))
    else:
        pat = re.compile(rf"^meanfx_{args.mode}_seed(\d+)\.pt$")
        seeds = sorted(int(m.group(1)) for m in
                       (pat.match(f.name) for f in d.glob(f"meanfx_{args.mode}_seed*.pt")) if m)
    if not seeds:
        raise SystemExit(f"{d} 에 {args.mode} 체크포인트가 없다")

    dev = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"[dev] {dev} · seed {len(seeds)}개: {seeds}")

    ds = None
    cfg0 = None
    written = 0
    for seed in seeds:
        jf = d / f"meanfx_{args.mode}_seed{seed}.json"
        pt = d / f"meanfx_{args.mode}_seed{seed}.pt"
        pz = d / f"preds_{args.mode}_seed{seed}.npz"
        for f in (jf, pt, pz):
            if not f.exists():
                raise SystemExit(f"없음: {f}")
        cfg = json.loads(jf.read_text())["config"]

        # 데이터는 seed 와 무관하므로 한 번만 읽는다. 단 config 가 바뀌면 멈춘다.
        keys = ("pairs", "cell_feat", "drug_feat", "target", "scaffold_ldo",
                "d_emb", "d_hidden", "dropout")
        if ds is None:
            cfg0 = {k: cfg.get(k) for k in keys}
            ds = m03.load_real(under_root(Path(cfg["pairs"])),
                               under_root(Path(cfg["cell_feat"])),
                               under_root(Path(cfg["drug_feat"])),
                               cfg["target"])
            print(f"[data] {len(ds.y):,} pairs | "
                  f"{ds.cell_feat.shape[0]:,} x {ds.drug_feat.shape[0]:,}")
        elif {k: cfg.get(k) for k in keys} != cfg0:
            raise SystemExit(f"seed {seed} 의 config 가 다르다 — 같은 실행이 아니다")

        tr, va, te = rebuild_split(ds, cfg, args.mode, seed)

        # 가드 1 — split 재현이 맞는지 저장된 test 예측으로 확인한다.
        stored = np.load(pz)
        if len(stored["y"]) != len(te):
            raise SystemExit(f"seed {seed}: test 행 {len(te):,} 재유도 vs "
                             f"저장 {len(stored['y']):,} — split 재현 실패")
        dev_y = float(np.abs(stored["y"] - ds.y[te]).max())
        if dev_y > 1e-5:
            raise SystemExit(f"seed {seed}: test 라벨 최대 편차 {dev_y:.2e} — 행 순서가 다르다")

        # mean effects 는 체크포인트에 그대로 있다. 다시 적합하지 않는다.
        ck = torch.load(pt, map_location="cpu", weights_only=False)
        mefx = ck["mean_effects"]
        me = m03.MeanEffects(mu=float(mefx["mu"]),
                             a=np.asarray(mefx["a"], dtype=np.float32),
                             b=np.asarray(mefx["b"], dtype=np.float32),
                             lam=float(mefx["lam"]))

        model = m03.MeanEffectsTwoTower(ds.cell_feat, ds.drug_feat,
                                        d_emb=int(cfg["d_emb"]),
                                        d_hidden=int(cfg["d_hidden"]),
                                        dropout=float(cfg["dropout"])).to(dev)
        model.load_state_dict(ck["state_dict"], strict=True)
        model.eval()  # dropout 을 끈다 — 켜두면 예측이 매번 달라진다

        cell_tr = ds.cell[tr]
        drug_tr = ds.drug[tr]
        naive_tr = me.offset(cell_tr, drug_tr)
        out = np.empty(len(tr), dtype=np.float32)
        with torch.no_grad():
            for s in range(0, len(tr), args.batch_size):
                e = min(s + args.batch_size, len(tr))
                ci = torch.as_tensor(cell_tr[s:e], device=dev)
                di = torch.as_tensor(drug_tr[s:e], device=dev)
                of = torch.as_tensor(naive_tr[s:e], device=dev)
                out[s:e] = model(ci, di, of).float().cpu().numpy()

        op = d / f"trainpreds_{args.mode}_seed{seed}.npz"
        np.savez_compressed(op, y=ds.y[tr].astype(np.float32),
                            naive=naive_tr.astype(np.float32),
                            model=out, cell=cell_tr, drug=drug_tr)
        rms = float(np.sqrt(np.mean((out - naive_tr) ** 2)))
        print(f"  seed {seed:2d}: 학습 행 {len(tr):,}  ||f_theta||={rms:.4f}  -> {op.name}")
        written += 1

    print(f"\n{written}개 seed 의 학습 행 예측을 복원했다 ({args.mode}).")
    print("08_paired_bootstrap.py / 18_conformal.py 가 수정 없이 읽는 모양이다.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
