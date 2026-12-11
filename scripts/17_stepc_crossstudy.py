#!/usr/bin/env python
"""
Score a trained Step C model on studies it has never seen (승부처 2, our side).

    17_stepc_crossstudy.py --stepc-dir <results/stepc_CTRPv2_LPO> \
        --train-data <data/processed/CTRPv2> --mode LPO --test GDSC2 GDSC1 CCLE

Why this exists. 15_crossstudy.sh puts the drevalpy models (naive + trees)
through the IMPROVE protocol, but Step C is not a drevalpy model, so that run
produces no cross-study number for it. Without this script the cross-study
table says what tree ensembles do when the study changes and says nothing at
all about our own model.

What it does. 03_train_meanfx.py saves a checkpoint per seed holding both the
network weights and the fitted mean effects (mu, a_c, b_d). This loads that
checkpoint, rebuilds the feature banks for the unseen study, and predicts:

    y_hat[c,d] = mu + a_c + b_d + f_theta(omics_c, SMILES_d)

a_c is the CTRPv2-fitted cell effect when that cell line was in CTRPv2, and
exactly 0 otherwise -- the same honest fallback 03 uses for an unseen level,
and the same thing drevalpy's NaiveMeanEffectsPredictor does when it transfers.
That makes the comparison between the two fair.

THREE PLACES THIS COULD SILENTLY LIE, and what is done about each.

 1. Gene order. 06_prepare_stepc_data.py selects genes as
    `[g for g in gene_list if g in expr.columns]`, so the column ORDER and
    COUNT depend on which genes that dataset's expression matrix happens to
    carry. Feeding GDSC2's own selection into a tower trained on CTRPv2's
    selection would permute the inputs and still produce plausible numbers.
    So the training selection is reconstructed and the test matrix is
    reindexed onto it; genes absent from the test study are filled with the
    TRAINING column mean (0 after standardisation) and counted out loud.
 2. Standardisation. The training features were z-scored with CTRPv2's own
    per-gene mean and sd. Re-standardising the test study with its OWN
    statistics would erase exactly the between-study shift we are trying to
    measure. The training scaler is recomputed and applied to the test study,
    and -- the guard that makes this trustworthy -- re-standardising the
    training matrix with it must reproduce cell_feat.npz to 1e-4, or the
    script stops. If 06's preprocessing ever changes, this fails loudly.
 3. Two different index spaces. The mean effects are indexed by the TRAINING
    id order; the feature banks are indexed by the TEST study's own order. Mix
    them up and every prediction is wrong while every shape still matches.
    They are kept in separate variables named me_* and bank_*.

Reported per test study, with the same metric definitions
16_crossstudy_report.py uses (imported from it, not re-implemented):

    within   the stored within-study test metrics from preds_<mode>_seed*.npz
    cross    this study
    dfull    the IMPROVE-style drop, whole set against whole set
    dmatch   within-study restricted to the drugs present in this study, so
             the drug mix is the same on both sides and what is left is the
             study change. Claim from this one.

`me_only` is the same model's mean-effects term with f_theta switched off: our
own naive floor, transferred the same way. If cross-study `model` does not beat
cross-study `me_only`, the learned interaction did not survive the study
change, which is itself the finding.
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
import torch

CELL_KEY = "cellosaurus_id"
DRUG_KEY = "pubchem_id"
# The column names 16_crossstudy_report.py's metric functions expect.
M_CELL, M_DRUG, M_Y, M_YHAT = "cell_line_name", "pubchem_id", "response", "predictions"


def load_sibling(name: str, stem: str):
    """Import a sibling script by path (module names cannot start with a digit).

    Imported rather than copied on purpose: the metric definitions and the
    feature-building steps must be the same code the rest of the pipeline runs,
    or the comparison is between two different measurements.
    """
    path = Path(__file__).resolve().parent / name
    spec = importlib.util.spec_from_file_location(stem, path)
    if spec is None or spec.loader is None:
        sys.exit(f"cannot import {path}")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[stem] = mod
    spec.loader.exec_module(mod)
    return mod


def expr_raw(ds: Path, m06, sel: list[str] | None) -> pd.DataFrame:
    """That study's expression matrix, optionally reindexed onto `sel`."""
    raw = m06.read_matrix(ds / m06.OMICS_FILES["expression"])
    if sel is None:
        return raw
    return raw.reindex(columns=sel)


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
    ap.add_argument("--stepc-dir", type=Path, required=True,
                    help="directory holding meanfx_<MODE>_seed*.pt")
    ap.add_argument("--train-data", type=Path, required=True,
                    help="data/processed/<DATASET> the model was trained on")
    ap.add_argument("--mode", default="LPO", choices=["LPO", "LCO", "LDO"])
    ap.add_argument("--test", nargs="+", required=True, help="unseen study names")
    ap.add_argument("--data-root", type=Path, default=None)
    ap.add_argument("--min-n", type=int, default=5)
    ap.add_argument("--max-seeds", type=int, default=0, help="0 = all")
    ap.add_argument("--csv", type=Path)
    ap.add_argument("--publish", action="store_true")
    ap.add_argument("--keep-train-pairs", action="store_true",
                    help="do NOT remove (cell, drug) pairs the model trained on "
                         "from the cross-study set (default: remove, as drevalpy "
                         "does -- see the note in main())")
    ap.add_argument("--dump-pairs", type=Path,
                    help="후보 쌍 전부를 status 와 함께 CSV 로 (25_xs_agreement.py 입력)")
    ap.add_argument("--dump-preds-root", type=Path, default=None,
                    help="write cross-study predictions so 08_paired_bootstrap.py "
                         "can run on them unchanged (see the note in main())")
    ap.add_argument("--allow-scale-mismatch", action="store_true",
                    help="score a test study whose expression is on a different "
                         "scale than the training study (the number is a unit "
                         "error, not a generalisation gap -- see below)")
    args = ap.parse_args()

    root = Path(os.environ.get("DRP_ROOT", str(Path.home() / "drp")))
    args.stepc_dir = under_root(args.stepc_dir, root)
    args.train_data = under_root(args.train_data, root)
    args.data_root = under_root(args.data_root, root)
    args.dump_preds_root = under_root(args.dump_preds_root, root)
    args.csv = under_root(args.csv, root)
    # 이것이 빠져서 --dump-pairs 가 jobd 클론 안에 8.2MB CSV 를 쓰고,
    # 그게 제어 저장소로 push 됐다. 경로 인자는 전부 여기를 지나야 한다.
    args.dump_pairs = under_root(args.dump_pairs, root)
    data_root = (args.data_root or root / "data" / "drevalpy").expanduser()
    m03 = load_sibling("03_train_meanfx.py", "meanfx")
    m06 = load_sibling("06_prepare_stepc_data.py", "prep")
    m16 = load_sibling("16_crossstudy_report.py", "xsreport")

    # ---- what the training build actually did ------------------------------
    mf = (args.train_data / "manifest.json").expanduser()
    if not mf.is_file():
        sys.exit(f"manifest 없음: {mf}")
    man = json.loads(mf.read_text())
    if man.get("add_omics"):
        sys.exit("add_omics 가 있는 모델은 아직 지원하지 않는다 "
                 "(피처 레이아웃 정렬이 발현 전용 가정에 묶여 있다)")
    if not man.get("standardized", True):
        sys.exit("--no-standardize 로 만든 입력은 지원하지 않는다")
    label, gene_list = man["label"], man["gene_list"]
    drug_kind = man["drug_features"]
    # Two names, and they are not interchangeable. `dataset` is the drevalpy
    # dataset: it resolves data/drevalpy/<dataset>/ and is what the
    # expression-scale table is keyed on. `out_name` identifies this particular
    # processed input (GDSC2_nz is GDSC2 with the zero-vector drugs dropped).
    # Using `dataset` for the published filename made GDSC2_nz write over
    # GDSC2's result, silently replacing one experiment's numbers with
    # another's -- caught before the queued job ran, not after.
    train_name = man["dataset"]
    out_name = man.get("out_name") or train_name
    print(f"train    : {out_name}"
          + (f" (데이터셋 {train_name})" if out_name != train_name else "")
          + f"  ({man['n_pairs']:,} pairs, "
          f"{man['n_cells']} cells, {man['n_drugs']} drugs)")
    print(f"label    : {label}   genes: {gene_list}   drugs: {drug_kind}")

    # Needed to know which (cell, drug) pairs each seed actually trained on.
    ds_tr = m03.load_real(args.train_data / "pairs.parquet",
                          args.train_data / "cell_feat.npz",
                          args.train_data / "drug_feat.npz", "auc")

    cz = np.load(args.train_data / "cell_feat.npz", allow_pickle=True)
    dz = np.load(args.train_data / "drug_feat.npz", allow_pickle=True)
    me_cell_ids = [str(x) for x in cz["ids"]]
    me_drug_ids = [str(x) for x in dz["ids"]]
    me_cmap = {k: i for i, k in enumerate(me_cell_ids)}
    me_dmap = {k: i for i, k in enumerate(me_drug_ids)}
    train_bank_cell = cz["X"].astype(np.float32)
    train_bank_drug = dz["X"].astype(np.float32)

    # ---- reconstruct the training gene selection and scaler ---------------
    train_ds = data_root / train_name
    genes = m06.load_gene_list(data_root, gene_list)
    raw_train = expr_raw(train_ds, m06, None)
    sel = [g for g in (genes or raw_train.columns) if g in raw_train.columns]
    fill_train = raw_train[sel]
    fill_train = fill_train.fillna(fill_train.mean(numeric_only=True)).fillna(0.0)
    mu_g = fill_train.mean(axis=0)
    sd_g = fill_train.std(axis=0).replace(0, 1.0)
    print(f"genes    : {len(sel)}/{len(genes or sel)} selected on {train_name}")

    # The guard. If 06's preprocessing drifts, this is where it is caught --
    # not three tables later.
    recon = ((fill_train.reindex(index=me_cell_ids) - mu_g) / sd_g)
    recon = recon.fillna(0.0).to_numpy(np.float32)
    if recon.shape != train_bank_cell.shape:
        sys.exit(f"스케일러 재현 실패: shape {recon.shape} != {train_bank_cell.shape}")
    dev = float(np.abs(recon - train_bank_cell).max())
    if not np.isfinite(dev) or dev > 1e-4:
        sys.exit(f"스케일러 재현 실패: 최대 편차 {dev:.3g} > 1e-4. "
                 "06_prepare_stepc_data.py 의 전처리가 바뀌었다면 이 스크립트를 맞춰야 한다")
    print(f"scaler   : 학습 피처 재현 확인 (최대 편차 {dev:.2g})")

    # ---- checkpoints -------------------------------------------------------
    ckpts = sorted(args.stepc_dir.glob(f"meanfx_{args.mode}_seed*.pt"),
                   key=lambda p: int(p.stem.split("seed")[-1]))
    if args.max_seeds:
        ckpts = ckpts[: args.max_seeds]
    if not ckpts:
        sys.exit(f"체크포인트 없음: {args.stepc_dir}/meanfx_{args.mode}_seed*.pt")
    print(f"seeds    : {len(ckpts)}개  ({', '.join(p.stem.split('seed')[-1] for p in ckpts)})")
    dev_t = "cuda" if torch.cuda.is_available() else "cpu"
    print(f"device   : {dev_t}")

    # 03 은 make_split 에 scaffold 인자를 주지 않는다: main() 이 약물 축을
    # scaffold id 로 바꿔 그것을 split key 로 넘긴다(03:393-402). 18_conformal.py
    # 는 이것을 복제하는데 이 파일에는 없었다 — scaffold 로 학습한 체크포인트에
    # 대해 학습 쌍 집합이 조용히 틀리고, 18 에 있는 가드도 여기엔 없었다.
    # 같은 규칙을 두 곳에 적으면 한 곳을 잊는다(§05-2); 이번에도 그랬다.
    _cfg0_p = args.stepc_dir / f"meanfx_{args.mode}_seed0.json"
    _scaffold = bool(json.loads(_cfg0_p.read_text())["config"].get("scaffold_ldo", False)) \
        if _cfg0_p.is_file() else False
    split_key_tr = ds_tr.drug
    if args.mode == "LDO" and _scaffold:
        if ds_tr.smiles is None:
            print("  [warn] scaffold 실행인데 npz 에 SMILES 가 없다 — 약물 단위로 간다",
                  file=sys.stderr)
        else:
            split_key_tr = m03.scaffold_groups(ds_tr.smiles)[ds_tr.drug]
            print(f"split key: scaffold {len(set(split_key_tr.tolist()))}개")

    def model_cfg(seed: str) -> dict:
        j = args.stepc_dir / f"meanfx_{args.mode}_seed{seed}.json"
        cfg = json.loads(j.read_text())["config"] if j.is_file() else {}
        return {"d_emb": int(cfg.get("d_emb", 128)),
                "d_hidden": int(cfg.get("d_hidden", 512)),
                "dropout": float(cfg.get("dropout", 0.2))}

    # ---- within-study, from what 03 already stored -------------------------
    rows: list[dict] = []
    within_frames: dict[str, pd.DataFrame] = {}
    for p in ckpts:
        seed = p.stem.split("seed")[-1]
        np_ = args.stepc_dir / f"preds_{args.mode}_seed{seed}.npz"
        if not np_.is_file():
            print(f"  [warn] {np_.name} 없음 — within-study 비교에서 제외", file=sys.stderr)
            continue
        z = np.load(np_, allow_pickle=True)
        within_frames[seed] = pd.DataFrame({
            M_CELL: np.asarray(me_cell_ids, dtype=object)[z["cell"]],
            M_DRUG: np.asarray(me_drug_ids, dtype=object)[z["drug"]],
            M_Y: z["y"].astype(float),
            M_YHAT: z["model"].astype(float),
            "me_only": z["naive"].astype(float),
        })
    if not within_frames:
        sys.exit("within-study 예측을 하나도 읽지 못했다")

    for which, col in (("model", M_YHAT), ("me_only", "me_only")):
        per = []
        for d in within_frames.values():
            # Build the frame rather than renaming: the source frame already
            # has a `predictions` column, so renaming me_only onto it produces
            # two columns of that name and a (n,2) selection downstream.
            f = d[[M_CELL, M_DRUG, M_Y]].assign(**{M_YHAT: d[col].to_numpy(float)})
            per.append(m16.fold_metrics(f, args.min_n))
        rows.append({"test": out_name, "scope": "within", "which": which,
                     "basis": "full", **m16.agg(per)})

    # ---- each unseen study -------------------------------------------------
    for test in args.test:
        test_ds = data_root / test
        if not test_ds.is_dir():
            print(f"  [skip] {test}: {test_ds} 없음", file=sys.stderr)
            continue
        # The expression matrices in this data drop come on two scales: linear
        # TPM for CTRPv1/CTRPv2/CCLE and log2 for the rest (drevalpy records
        # this as TPM_DATASETS; measured here, median 56.2 vs 7.54 over the 270
        # landmark genes). The towers were fitted on one of them, and feeding
        # the other through the training z-scaler turns every cell line of a
        # gene with mean 126 / sd 369 into z = -0.32. The resulting score is a
        # unit error, so it is refused rather than printed next to real numbers.
        # The scale check lives in 16_crossstudy_report.py so there is one copy.
        if m16.scale_mismatch(train_name, test) and not args.allow_scale_mismatch:
            print(f"  [skip] {test}: 발현 스케일 불일치 — {train_name} 은 "
                  f"{'선형 TPM' if train_name in m16.TPM_DATASETS else 'log2'}, "
                  f"{test} 은 {'log2' if train_name in m16.TPM_DATASETS else '선형 TPM'}. "
                  f"이 쌍의 점수는 단위 오차다. 같은 스케일 쌍을 쓰라 "
                  f"(GDSC2→GDSC1, CTRPv2→CCLE). 굳이 보려면 "
                  f"--allow-scale-mismatch.", file=sys.stderr)
            continue
        print(f"\n--- {test} ---")

        resp = pd.read_csv(test_ds / f"{test}.csv",
                           dtype={DRUG_KEY: str, "cell_line_name": str},
                           low_memory=False)
        if label not in resp.columns:
            print(f"  [skip] {test}: '{label}' 컬럼이 없다", file=sys.stderr)
            continue
        resp[DRUG_KEY] = resp[DRUG_KEY].astype(str).str.replace(",", "", regex=False)
        resp[CELL_KEY] = resp[CELL_KEY].astype(str)
        pairs = (resp[[CELL_KEY, DRUG_KEY, label]].dropna(subset=[label])
                 .groupby([CELL_KEY, DRUG_KEY], as_index=False)[label].mean())

        # cells: training selection, training scaler, training mean for a gene
        # this study does not carry.
        raw_test = expr_raw(test_ds, m06, sel)
        missing = [g for g in sel if raw_test[g].isna().all()]
        Xc = raw_test.copy()
        for g in sel:
            Xc[g] = Xc[g].fillna(mu_g[g])
        Xc = ((Xc - mu_g) / sd_g).fillna(0.0)
        bank_cell_ids = [str(i) for i in Xc.index]
        bank_cell = Xc.to_numpy(np.float32)
        print(f"  cells  : {len(bank_cell_ids)} · 결측 유전자 {len(missing)}/{len(sel)}")

        # drugs: same featurizer; a zero vector is a drug with no structure, and
        # keeping it would assert that all such drugs are identical (the defect
        # 06 now drops by default).
        bank_drug_ids = sorted(pairs[DRUG_KEY].unique())
        Xd, _smi = m06.build_drug_features(test_ds, drug_kind, bank_drug_ids)
        Xd = np.nan_to_num(Xd.astype(np.float32), nan=0.0)
        keep = np.abs(Xd).sum(1) != 0
        if (~keep).any():
            print(f"  drugs  : 특징 0벡터 {int((~keep).sum())}개 제외")
            bank_drug_ids = [d for d, k in zip(bank_drug_ids, keep) if k]
            Xd = Xd[keep]
        bank_drug = Xd

        bank_cmap = {k: i for i, k in enumerate(bank_cell_ids)}
        bank_dmap = {k: i for i, k in enumerate(bank_drug_ids)}
        before = len(pairs)
        # 교차 구현 합의 검사(25)용. 버려지는 쌍도 이유와 함께 남겨야
        # "행 수가 다르다"가 결함인지 선언된 필터인지 구별할 수 있다.
        pairs_all = pairs[[CELL_KEY, DRUG_KEY]].copy()
        pairs = pairs[pairs[CELL_KEY].isin(bank_cmap) & pairs[DRUG_KEY].isin(bank_dmap)]
        if pairs.empty:
            print(f"  [skip] {test}: 피처와 겹치는 쌍이 없다", file=sys.stderr)
            continue
        cell_s = pairs[CELL_KEY].to_numpy(dtype=object)
        drug_s = pairs[DRUG_KEY].to_numpy(dtype=object)
        y = pairs[label].to_numpy(np.float32)
        bank_ci = np.array([bank_cmap[c] for c in cell_s], np.int64)
        bank_di = np.array([bank_dmap[d] for d in drug_s], np.int64)
        # Separate index space: -1 marks "not in the training study", which
        # contributes effect 0, exactly as 03 does for an unseen level.
        me_ci = np.array([me_cmap.get(c, -1) for c in cell_s], np.int64)
        me_di = np.array([me_dmap.get(d, -1) for d in drug_s], np.int64)
        seen_c = float((me_ci >= 0).mean())
        seen_d = float((me_di >= 0).mean())
        print(f"  pairs  : {len(pairs):,}/{before:,} · 학습에서 본 세포주 "
              f"{seen_c:.1%} · 본 약물 {seen_d:.1%}")

        ci_t = torch.as_tensor(bank_ci, device=dev_t)
        di_t = torch.as_tensor(bank_di, device=dev_t)

        per_model, per_me, per_lf = [], [], []
        frames_model, frames_me = [], []
        keep_masks: list[np.ndarray] = []
        for p in ckpts:
            seed = p.stem.split("seed")[-1]

            # Remove the pairs THIS seed trained on. drevalpy does exactly this
            # for LPO cross-study (experiment.py:821-827) and it was read,
            # understood and written into a job file the day before this script
            # was first written without it -- see §05-2 of the design note.
            #
            # Why it matters: GDSC2 and GDSC1 share 93,543 pairs, and with a 70%
            # training split roughly 65,000 of them are pairs the model saw. The
            # label is a fresh measurement from the other study, so this is not
            # label leakage, but the model may have memorised the pair, and those
            # rows sit inside the "seen drug" subset that carries the claim.
            # Early-stopping rows count as training here, matching drevalpy's
            # train_dataset.add_rows(early_stopping_dataset).
            keep = np.ones(len(pairs), bool)
            if not args.keep_train_pairs:
                tr_i, va_i, te_i = m03.make_split(ds_tr.cell, split_key_tr,
                                                  args.mode, int(seed))
                # 가드: 재유도한 test 집합이 저장된 예측과 맞는지. 틀리면 학습 쌍
                # 집합이 틀리고 겹침 제거가 엉뚱한 행을 지운다 — 조용히.
                _st = within_frames.get(seed)
                if _st is not None and len(te_i) != len(_st):
                    sys.exit(f"seed {seed}: split 재유도가 저장된 예측과 다르다 "
                             f"(재유도 {len(te_i):,}행 / 저장 {len(_st):,}행). "
                             f"scaffold={_scaffold} 로 풀었는데 맞지 않는다면 "
                             f"03_train_meanfx.py 의 split 규칙이 바뀐 것이다.")
                fit_i = np.concatenate([tr_i, va_i])
                trained = {(me_cell_ids[c], me_drug_ids[d])
                           for c, d in zip(ds_tr.cell[fit_i], ds_tr.drug[fit_i])}
                keep = np.fromiter(((c, d) not in trained
                                    for c, d in zip(cell_s, drug_s)),
                                   bool, len(pairs))
                if seed == ckpts[0].stem.split("seed")[-1]:
                    print(f"  겹침   : seed {seed} 에서 학습 쌍 "
                          f"{int((~keep).sum()):,}개 제외 → 채점 {int(keep.sum()):,}행")
            keep_masks.append(keep)
            ck = torch.load(p, map_location="cpu", weights_only=False)
            me = ck["mean_effects"]
            a, b = np.asarray(me["a"], np.float64), np.asarray(me["b"], np.float64)
            off = np.full(len(pairs), float(me["mu"]))
            off[me_ci >= 0] += a[me_ci[me_ci >= 0]]
            off[me_di >= 0] += b[me_di[me_di >= 0]]

            cfg = model_cfg(seed)
            model = m03.MeanEffectsTwoTower(train_bank_cell, train_bank_drug, **cfg)
            model.load_state_dict(ck["state_dict"], strict=True)
            # Swap the banks AFTER a strict load, so a changed architecture is
            # still caught by the load rather than hidden by a reshape.
            model.cell_bank = torch.as_tensor(bank_cell)
            model.drug_bank = torch.as_tensor(bank_drug)
            model = model.to(dev_t).eval()

            res = np.empty(len(pairs), np.float32)
            with torch.no_grad(), torch.autocast("cuda", torch.bfloat16,
                                                 enabled=(dev_t == "cuda")):
                for s in range(0, len(pairs), 65536):
                    e = min(s + 65536, len(pairs))
                    res[s:e] = model.residual(ci_t[s:e], di_t[s:e]).float().cpu().numpy()

            base = pd.DataFrame({M_CELL: cell_s, M_DRUG: drug_s, M_Y: y.astype(float)})
            fm = base.assign(**{M_YHAT: off + res})
            fe = base.assign(**{M_YHAT: off})
            frames_model.append(fm)
            frames_me.append(fe)
            per_model.append(m16.fold_metrics(fm[keep], args.min_n))
            per_me.append(m16.fold_metrics(fe[keep], args.min_n))
            # me_only 는 *전이된* floor 다 -- 학습 연구에서 적합한 mean
            # effects 를 그대로 들고 온 것이므로, 그것을 이겼다는 말은
            # 망가진 baseline 을 이겼다는 말이다. 목표 연구의 라벨로 직접
            # 적합한 floor 를 같은 행에서 out-of-fold 로 함께 낸다
            # (규칙 xs-local-floor). 구현은 16 에 한 번만 있다.
            bl = base[keep][[M_CELL, M_DRUG, M_Y]].copy()
            bl[M_YHAT] = m16.local_floor_preds(bl)
            per_lf.append(m16.fold_metrics(bl, args.min_n))

        rows.append({"test": test, "scope": "cross", "which": "model",
                     "basis": "full", "seen_cell": seen_c, "seen_drug": seen_d,
                     **m16.agg(per_model)})
        rows.append({"test": test, "scope": "cross", "which": "me_only",
                     "basis": "full", "seen_cell": seen_c, "seen_drug": seen_d,
                     **m16.agg(per_me)})
        rows.append({"test": test, "scope": "cross", "which": "local_floor",
                     "basis": "full", "seen_cell": seen_c, "seen_drug": seen_d,
                     **m16.agg(per_lf)})
        if args.dump_pairs is not None:
            # status: scored / dropped:no_features / dropped:overlap.
            # overlap 은 seed 마다 다르므로 seed 0 을 기준으로 적고, 그것을
            # 파일에 명시한다 -- 기준을 숨기면 25 가 비교할 수 없다.
            st = pd.Series("dropped:no_features", index=pairs_all.index, dtype=object)
            kept_idx = pairs.index
            st.loc[kept_idx] = np.where(keep_masks[0], "scored", "dropped:overlap")
            out = pairs_all.rename(columns={CELL_KEY: "cell_line_name",
                                            DRUG_KEY: "pubchem_id"}).copy()
            out["status"] = st.to_numpy()
            out["overlap_basis"] = "seed0"
            dp = args.dump_pairs
            if dp.is_dir() or dp.suffix == "":
                dp.mkdir(parents=True, exist_ok=True)
                dp = dp / f"xspairs_{out_name}_{args.mode}_{test}.csv"
            dp.parent.mkdir(parents=True, exist_ok=True)
            out.to_csv(dp, index=False)
            print(f"  pairs  : {dp}  ({len(out):,} 후보 · scored "
                  f"{int((out.status == 'scored').sum()):,})")

        # Dump for 08_paired_bootstrap.py. Deliberately shaped so 08 needs NO
        # changes: it globs preds_<MODE>_seed*.npz in a directory and expects
        # y / naive / model / cell / drug, so each subset gets its own
        # directory and the test study name lives in the directory name. 08 is
        # the most delicate script here -- the row bootstrap for RMSE and the
        # cluster bootstrap over DRUGS for per-drug r -- and the way to keep it
        # trustworthy is to not touch it.
        #
        # `naive` is me_only, the same checkpoint with f_theta switched off, so
        # the pairing is exact: identical rows, identical mean effects, the
        # interaction term the only difference.
        if args.dump_preds_root is not None:
            for part, mask in (("", np.ones(len(pairs), bool)),
                               ("_seen", me_di >= 0), ("_unseen", me_di < 0)):
                if (mask & keep_masks[0]).sum() < 50:
                    continue
                dd = (args.dump_preds_root /
                      f"xsboot_{out_name}_{args.mode}_{test}{part}")
                dd.mkdir(parents=True, exist_ok=True)
                for p_ck, fm, fe, kp in zip(ckpts, frames_model, frames_me, keep_masks):
                    sd_ = p_ck.stem.split("seed")[-1]
                    sel = mask & kp
                    np.savez_compressed(
                        dd / f"preds_{args.mode}_seed{sd_}.npz",
                        y=fm[M_Y].to_numpy(np.float32)[sel],
                        naive=fe[M_YHAT].to_numpy(np.float32)[sel],
                        model=fm[M_YHAT].to_numpy(np.float32)[sel],
                        cell=bank_ci[sel], drug=bank_di[sel])
                # 같은 행을 local floor 와 쌍으로도 덤프한다. naive 칸에
                # 전이된 floor 대신 목표 연구 라벨로 적합한 floor 를 넣으면,
                # 08 은 손대지 않고 그대로 "모델 대 정직한 baseline" 을
                # 약물 cluster bootstrap 까지 판정한다.
                ddl = (args.dump_preds_root /
                       f"xsboot_{out_name}_{args.mode}_{test}{part}_vslocal")
                ddl.mkdir(parents=True, exist_ok=True)
                for p_ck, fm, kp in zip(ckpts, frames_model, keep_masks):
                    sd_ = p_ck.stem.split("seed")[-1]
                    sel = mask & kp
                    bl = fm[sel][[M_CELL, M_DRUG, M_Y]].copy()
                    bl[M_YHAT] = m16.local_floor_preds(bl)
                    np.savez_compressed(
                        ddl / f"preds_{args.mode}_seed{sd_}.npz",
                        y=fm[M_Y].to_numpy(np.float32)[sel],
                        naive=bl[M_YHAT].to_numpy(np.float32),
                        model=fm[M_YHAT].to_numpy(np.float32)[sel],
                        cell=bank_ci[sel], drug=bank_di[sel])
                print(f"  dumped : {ddl}  (local floor 쌍)")
                print(f"  dumped : {dd}  (seed 별 {int((mask & keep_masks[0]).sum()):,} 행 전후 "
                      f"x {len(ckpts)} seed)")

        # Seen vs unseen drug, on the same predictions. b_d exists only for a
        # drug the training study screened, and f_theta has only ever been
        # shown that drug's surface; a drug the training study never saw is an
        # LDO case that happens to live in another study. Keeping the two in
        # one average hides which of the two is failing.
        for part, mask in (("seen", me_di >= 0), ("unseen", me_di < 0)):
            if mask.sum() < 50:
                continue
            sub_model, sub_me, sub_lf = [], [], []
            for pm, pe, kp in zip(frames_model, frames_me, keep_masks):
                sel = mask & kp
                if sel.sum() < 50:
                    continue
                sub_model.append(m16.fold_metrics(pm[sel], args.min_n))
                sub_me.append(m16.fold_metrics(pe[sel], args.min_n))
                bl = pm[sel][[M_CELL, M_DRUG, M_Y]].copy()
                bl[M_YHAT] = m16.local_floor_preds(bl)
                sub_lf.append(m16.fold_metrics(bl, args.min_n))
            if not sub_model:
                continue
            rows.append({"test": test, "scope": "cross", "which": "model",
                         "basis": f"drug:{part}", **m16.agg(sub_model)})
            rows.append({"test": test, "scope": "cross", "which": "me_only",
                         "basis": f"drug:{part}", **m16.agg(sub_me)})
            if sub_lf:
                rows.append({"test": test, "scope": "cross", "which": "local_floor",
                             "basis": f"drug:{part}", **m16.agg(sub_lf)})

        # Same drug mix on both sides.
        shared = set(bank_drug_ids)
        for which, col in (("model", M_YHAT), ("me_only", "me_only")):
            per = []
            for d in within_frames.values():
                k = d[d[M_DRUG].isin(shared)]
                if not len(k):
                    continue
                f = k[[M_CELL, M_DRUG, M_Y]].assign(**{M_YHAT: k[col].to_numpy(float)})
                per.append(m16.fold_metrics(f, args.min_n))
            if per:
                rows.append({"test": out_name, "scope": "within", "which": which,
                             "basis": f"matched:{test}", **m16.agg(per)})

    tab = pd.DataFrame(rows)

    # 규칙 xs-local-floor. 16 과 같은 가드를, 같은 구현으로 17 에도 둔다 --
    # cross-study 점수를 내는 경로가 둘이므로 한쪽만 막으면 규칙은 절반만
    # 강제된다. model 행마다 같은 (test, basis) 의 local_floor 행이 있어야
    # 하고, 없으면 보고서를 내지 않는다.
    # within 행도 which="model" 이므로 cross 행으로 먼저 좁힌다. 규칙은
    # cross-study 점수에 대한 것이고, within 쪽 floor 는 같은 연구에서
    # 적합한 것이라 애초에 local floor 다.
    if missing_lf := m16.local_floor_missing(
            [r for r in rows if r.get("scope") == "cross"],
            key=("test", "basis"), field="which", cross="model"):
        sys.exit("local_floor 짝이 없는 cross 행이 있다 -- 보고서를 내지 않는다.\n"
                 + "\n".join(f"  {k}" for k in missing_lf[:10]))

    if args.csv:
        args.csv.parent.mkdir(parents=True, exist_ok=True)
        tab.to_csv(args.csv, index=False)
        print(f"\nwrote {args.csv}")

    lines: list[str] = []

    def emit(s: str = "") -> None:
        lines.append(s)
        print(s)

    tests = [t for t in tab[(tab.scope == "cross") & (tab.basis == "full")]["test"].unique()]
    emit()
    emit("=" * 78)
    emit(f"Step C — {out_name} 학습 / {args.mode} / {len(ckpts)} seed")
    emit("=" * 78)
    for metric, better in (("rmse", "low"), ("drug_r", "high"), ("cell_r", "high")):
        emit()
        emit(f"--- {metric}  ({'낮을수록' if better == 'low' else '높을수록'} 좋다) ---")
        hdr = f"  {'':9s} {'within':>9s}"
        for t in tests:
            hdr += f" {t:>9s} {'dfull':>8s} {'dmatch':>8s}"
        emit(hdr)
        for which in ("model", "me_only"):
            w = tab[(tab.which == which) & (tab.scope == "within") & (tab.basis == "full")]
            if w.empty:
                continue
            wv = float(w.iloc[0][metric])
            line = f"  {which:9s} {wv:9.4f}"
            for t in tests:
                c = tab[(tab.which == which) & (tab.scope == "cross")
                        & (tab.test == t) & (tab.basis == "full")]
                mm = tab[(tab.which == which) & (tab.basis == f"matched:{t}")]
                if c.empty:
                    line += f" {'—':>9s} {'—':>8s} {'—':>8s}"
                    continue
                cv = float(c.iloc[0][metric])

                def drop(ref: float) -> str:
                    if not (np.isfinite(ref) and np.isfinite(cv)):
                        return f"{'—':>8s}"
                    return f"{(cv - ref) if better == 'low' else (ref - cv):+8.4f}"

                mref = float(mm.iloc[0][metric]) if not mm.empty else float("nan")
                line += f" {cv:9.4f} {drop(wv)} {drop(mref)}"
            emit(line)
    emit()
    emit("  dfull/dmatch: 양수 = 연구가 바뀌면서 나빠졌다.")
    emit("  me_only = 같은 모델의 mean-effects 항만 (f_theta 끔). 우리 쪽 floor다.")

    for t in tests:
        parts = [b for b in ("drug:seen", "drug:unseen")
                 if not tab[(tab.test == t) & (tab.basis == b)].empty]
        if not parts:
            continue
        emit()
        emit(f"--- {t}: 학습에서 본 약물 / 못 본 약물 분리 ---")
        emit(f"  {'':9s} " + " ".join(f"{b.split(':')[1]:>10s} {'rmse':>8s} {'drug_r':>8s}"
                                      for b in parts))
        for which in ("model", "me_only"):
            line = f"  {which:9s} "
            for b in parts:
                r = tab[(tab.test == t) & (tab.basis == b) & (tab.which == which)]
                if r.empty:
                    line += f" {'—':>10s} {'—':>8s} {'—':>8s}"
                    continue
                r = r.iloc[0]
                line += f" {int(r['n']):>10,} {r['rmse']:8.4f} {r['drug_r']:8.4f}"
            emit(line)
        emit("  못 본 약물 쪽은 b_d = 0 이고 f_theta 도 그 약물을 본 적이 없다 —")
        emit("  다른 연구에 들어앉은 LDO 다. 두 쪽이 다르면 cross-study 낙폭의")
        emit("  정체는 연구 변화가 아니라 미지 약물이다.")

    emit()
    for t in tests:
        # 전이된 floor 가 아니라 목표 연구에서 직접 적합한 floor 와의 비교.
        for b in sorted(tab[tab.scope == "cross"].basis.unique()):
            lf = tab[(tab.which == "local_floor") & (tab.scope == "cross")
                     & (tab.basis == b)]
            md = tab[(tab.which == "model") & (tab.scope == "cross")
                     & (tab.basis == b)]
            fo = tab[(tab.which == "me_only") & (tab.scope == "cross")
                     & (tab.basis == b)]
            if lf.empty or md.empty:
                continue
            l_, m_, f_ = (float(lf.rmse.iloc[0]), float(md.rmse.iloc[0]),
                          float(fo.rmse.iloc[0]) if not fo.empty else float("nan"))
            emit(f"  [{b}] local floor {l_:.4f} (목표 연구 라벨, out-of-fold "
                 f"{m16.LOCAL_FLOOR_FOLDS}폴드) · 전이된 floor 는 ×{f_ / l_:.2f}")
            emit(f"      model {m_:.4f} → local floor 대비 "
                 f"{100.0 * (m_ - l_) / l_:+.1f}%  "
                 f"(drug_r {float(md.drug_r.iloc[0]):.4f} 대 "
                 f"{float(lf.drug_r.iloc[0]):.4f}, cell_r "
                 f"{float(md.cell_r.iloc[0]):.4f} 대 {float(lf.cell_r.iloc[0]):.4f})")
        emit()

        mo = tab[(tab.which == "model") & (tab.scope == "cross")
                 & (tab.test == t) & (tab.basis == "full")]
        fl = tab[(tab.which == "me_only") & (tab.scope == "cross")
                 & (tab.test == t) & (tab.basis == "full")]
        if mo.empty or fl.empty:
            continue
        m_, f_ = float(mo.iloc[0]["rmse"]), float(fl.iloc[0]["rmse"])
        emit(f"  {t}: model {m_:.4f} vs me_only {f_:.4f} → "
             f"{'floor 아래' if m_ < f_ else 'floor 를 못 넘었다'}  "
             f"(n={int(mo.iloc[0]['n']):,}, 약물 {int(mo.iloc[0]['n_drug'])}, "
             f"세포주 {int(mo.iloc[0]['n_cell'])}, 본 약물 {mo.iloc[0]['seen_drug']:.0%})")
    emit()
    emit("seed 간 표준편차는 CSV 의 *_sd 열에 있다. 그 안쪽 차이는 우위가 아니다.")

    if args.publish:
        ctl = Path(os.environ.get("DRP_CONTROL", str(root / "control")))
        if (ctl / ".git").is_dir():
            (ctl / "results").mkdir(parents=True, exist_ok=True)
            md = ctl / "results" / f"crossstudy_stepc_{out_name}_{args.mode}.md"
            md.write_text(
                f"# Step C cross-study — {out_name} / {args.mode}\n\n"
                "_generated by 17_stepc_crossstudy.py_\n\n"
                "같은 체크포인트를 학습 연구 내부와 처음 보는 연구에서 각각 채점한다.\n"
                "`me_only` 는 f_theta 를 끈 같은 모델 — 우리 쪽 floor.\n"
                "`dmatch` 는 within 쪽을 해당 연구의 약물로 제한한 값이다.\n\n"
                "```\n" + "\n".join(lines) + "\n```\n", encoding="utf-8")
            print(f"\npublished: {md}")
        else:
            print(f"\n[warn] control repo 없음: {ctl}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
