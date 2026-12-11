#!/usr/bin/env python
"""
Step C -- mean-effects residual two-tower model for cancer drug response.

    y_hat[c,d] = mu + a_c + b_d + f_theta(omics_c, SMILES_d)
                 '-----------'   '---------------------------'
                  naive floor       interaction residual only

Why this shape. DrEval (Nat Commun 2026) found that deep DRP models barely beat
a naive "mean + cell effect + drug effect" predictor, because a model can score
well by learning each drug's mean response. Here that predictor is built into
the architecture as a fixed offset fitted on the training split only, so the
network can earn its keep in exactly one way: by predicting the interaction
residual. Two consequences worth having:

  * the naive baseline is a guaranteed floor, not a competitor;
  * ||f_theta|| is a direct readout of how much real interaction was learned,
    which is reported every epoch as `res_rms`.

Under LCO the held-out cell lines have no a_c and under LDO the held-out drugs
have no b_d (shrinkage drives unseen levels to 0), so on those splits the
offset degenerates and the residual network has to carry the prediction. That
is the intended behaviour, and the reason LDO is the split that matters.

Hardware: NVIDIA RTX PRO 5000 Blackwell (sm_120). bf16 autocast, no GradScaler
(bf16 has fp32's exponent range, so loss scaling is unnecessary). The whole
dataset is small enough to live on the GPU, so there is no DataLoader at all.

Smoke test, no data needed:
    python 03_train_meanfx.py --synthetic --test-mode LDO --epochs 30

Real run:
    python 03_train_meanfx.py \
        --pairs       /data/drp/data/processed/pairs.parquet \
        --cell-feat   /data/drp/data/processed/cell_feat.npz \
        --drug-feat   /data/drp/data/processed/drug_feat.npz \
        --test-mode   LDO --seed 0
"""
from __future__ import annotations

import argparse
import json
import os
import math
import time
from dataclasses import dataclass, asdict
from pathlib import Path

import numpy as np
import torch
import torch.nn as nn
from scipy import stats

# Blackwell: enable TF32 for the fp32 ops that remain outside autocast.
torch.backends.cuda.matmul.allow_tf32 = True
torch.backends.cudnn.allow_tf32 = True
torch.set_float32_matmul_precision("high")


# ----------------------------------------------------------------------------
# 1. Mean effects  (fitted on TRAIN ONLY -- this is where leakage would hide)
# ----------------------------------------------------------------------------
@dataclass
class MeanEffects:
    """mu + a_c + b_d with count-based shrinkage.

    Alternating ridge updates. An index never seen in training gets count 0,
    hence effect exactly 0 -- which is the correct, honest fallback for an
    unseen cell line (LCO) or unseen drug (LDO).
    """

    mu: float
    a: np.ndarray  # (n_cells,)
    b: np.ndarray  # (n_drugs,)
    lam: float

    @staticmethod
    def fit(y: np.ndarray, cell: np.ndarray, drug: np.ndarray,
            n_cells: int, n_drugs: int, lam: float = 5.0, n_iter: int = 50) -> "MeanEffects":
        y = y.astype(np.float64)
        mu = float(y.mean())
        a = np.zeros(n_cells, dtype=np.float64)
        b = np.zeros(n_drugs, dtype=np.float64)
        n_c = np.bincount(cell, minlength=n_cells).astype(np.float64)
        n_d = np.bincount(drug, minlength=n_drugs).astype(np.float64)
        for _ in range(n_iter):
            r = y - mu - b[drug]
            a = np.bincount(cell, weights=r, minlength=n_cells) / (n_c + lam)
            r = y - mu - a[cell]
            b = np.bincount(drug, weights=r, minlength=n_drugs) / (n_d + lam)
        return MeanEffects(mu=mu, a=a.astype(np.float32), b=b.astype(np.float32), lam=lam)

    def offset(self, cell: np.ndarray, drug: np.ndarray) -> np.ndarray:
        return (self.mu + self.a[cell] + self.b[drug]).astype(np.float32)


# ----------------------------------------------------------------------------
# 2. Splits  (LPO / LCO / LDO, per nf-core/drugresponseeval definitions)
# ----------------------------------------------------------------------------
def make_split(cell: np.ndarray, drug: np.ndarray, mode: str, seed: int,
               test_frac: float = 0.2, val_frac: float = 0.1
               ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (train_idx, val_idx, test_idx) over pair rows.

    LPO -- hold out random (cell, drug) pairs; both may appear in training.
    LCO -- hold out whole cell lines.
    LDO -- hold out whole drugs.
    Val is carved out the same way as test, so model selection never sees the
    held-out axis either.
    """
    rng = np.random.default_rng(seed)
    n = len(cell)
    mode = mode.upper()

    if mode == "LPO":
        perm = rng.permutation(n)
        n_test = int(round(n * test_frac))
        n_val = int(round(n * val_frac))
        return perm[n_test + n_val:], perm[n_test:n_test + n_val], perm[:n_test]

    key = cell if mode == "LCO" else drug
    if mode not in {"LCO", "LDO"}:
        raise ValueError(f"mode must be LPO, LCO or LDO; got {mode!r}")
    levels = np.unique(key)
    rng.shuffle(levels)
    n_test = max(1, int(round(len(levels) * test_frac)))
    n_val = max(1, int(round(len(levels) * val_frac)))
    test_lv = set(levels[:n_test].tolist())
    val_lv = set(levels[n_test:n_test + n_val].tolist())
    is_test = np.fromiter((k in test_lv for k in key), bool, n)
    is_val = np.fromiter((k in val_lv for k in key), bool, n)
    idx = np.arange(n)
    return idx[~(is_test | is_val)], idx[is_val], idx[is_test]


def scaffold_groups(smiles: list[str]) -> np.ndarray:
    """Bemis-Murcko scaffold id per drug, for an honest LDO split.

    A random LDO split happily puts two analogues of one series on both sides.
    Grouping by scaffold removes that freebie. Falls back to per-drug groups if
    RDKit is unavailable.
    """
    try:
        from rdkit import Chem, RDLogger
        from rdkit.Chem.Scaffolds import MurckoScaffold
        RDLogger.DisableLog("rdApp.*")
    except ImportError:
        print("[warn] RDKit missing -- scaffold split falls back to per-drug groups")
        return np.arange(len(smiles))
    out, seen = [], {}
    for smi in smiles:
        key = smi
        mol = Chem.MolFromSmiles(smi) if smi else None
        if mol is not None:
            try:
                key = MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False)
            except Exception:
                key = smi
        out.append(seen.setdefault(key, len(seen)))
    return np.asarray(out, dtype=np.int64)


# ----------------------------------------------------------------------------
# 3. Metrics  (decomposed -- pooled correlation is inflated and misleading)
# ----------------------------------------------------------------------------
def grouped_corr(y: np.ndarray, yhat: np.ndarray, groups: np.ndarray,
                 min_n: int = 5) -> tuple[float, float, int]:
    """Mean per-group Pearson and Spearman over groups with >= min_n points."""
    pear, spear = [], []
    order = np.argsort(groups, kind="stable")
    g_sorted = groups[order]
    bounds = np.flatnonzero(np.diff(g_sorted)) + 1
    for sl in np.split(order, bounds):
        if len(sl) < min_n:
            continue
        yy, pp = y[sl], yhat[sl]
        # np.unique, not std: a float32 std can underflow to 0 for data that
        # does vary. "At least two distinct values" is exactly the condition
        # that makes a correlation defined, and it silences scipy's
        # ConstantInputWarning at the source instead of muting the category.
        if np.unique(yy).size < 2 or np.unique(pp).size < 2:
            continue
        pear.append(float(np.corrcoef(yy, pp)[0, 1]))
        spear.append(float(stats.spearmanr(yy, pp).statistic))
    if not pear:
        return float("nan"), float("nan"), 0
    return float(np.mean(pear)), float(np.mean(spear)), len(pear)


def evaluate(y: np.ndarray, yhat: np.ndarray,
             cell: np.ndarray, drug: np.ndarray) -> dict[str, float]:
    resid = yhat - y
    rmse = float(np.sqrt(np.mean(resid ** 2)))
    mae = float(np.mean(np.abs(resid)))
    pooled = float(np.corrcoef(y, yhat)[0, 1]) if y.std() > 1e-8 else float("nan")
    pd_p, pd_s, n_d = grouped_corr(y, yhat, drug)
    pc_p, pc_s, n_c = grouped_corr(y, yhat, cell)
    return {
        "rmse": rmse, "mae": mae,
        "pooled_pearson": pooled,          # reported for comparability, not for claims
        "per_drug_pearson": pd_p, "per_drug_spearman": pd_s, "n_drugs_scored": n_d,
        "per_cell_pearson": pc_p, "per_cell_spearman": pc_s, "n_cells_scored": n_c,
    }


# ----------------------------------------------------------------------------
# 4. Model
# ----------------------------------------------------------------------------
class Tower(nn.Module):
    def __init__(self, d_in: int, d_hidden: int, d_out: int, dropout: float):
        super().__init__()
        self.net = nn.Sequential(
            nn.LayerNorm(d_in),
            nn.Linear(d_in, d_hidden), nn.GELU(), nn.Dropout(dropout),
            nn.Linear(d_hidden, d_out), nn.GELU(),
            nn.LayerNorm(d_out),
        )

    def forward(self, x):
        return self.net(x)


class MeanEffectsTwoTower(nn.Module):
    """Frozen feature banks + two towers + an interaction head that starts at 0.

    The head's last layer is zero-initialised, so at step 0 the model's output
    is exactly the naive mean-effects prediction. Training can only move it away
    from that floor by finding real interaction signal.
    """

    def __init__(self, cell_feat: np.ndarray, drug_feat: np.ndarray,
                 d_emb: int = 128, d_hidden: int = 512, dropout: float = 0.2):
        super().__init__()
        # Frozen banks: features are precomputed (pathway-pooled expression,
        # frozen molecular foundation-model embeddings), so no grad, no DataLoader.
        self.register_buffer("cell_bank",
                             torch.as_tensor(writable(cell_feat), dtype=torch.float32))
        self.register_buffer("drug_bank",
                             torch.as_tensor(writable(drug_feat), dtype=torch.float32))
        self.cell_tower = Tower(cell_feat.shape[1], d_hidden, d_emb, dropout)
        self.drug_tower = Tower(drug_feat.shape[1], d_hidden, d_emb, dropout)
        self.head = nn.Sequential(
            nn.Linear(3 * d_emb, d_hidden), nn.GELU(), nn.Dropout(dropout),
            nn.Linear(d_hidden, d_hidden // 2), nn.GELU(),
            nn.Linear(d_hidden // 2, 1),
        )
        last = self.head[-1]
        nn.init.zeros_(last.weight)
        nn.init.zeros_(last.bias)

    def residual(self, cell_idx, drug_idx):
        hc = self.cell_tower(self.cell_bank[cell_idx])
        hd = self.drug_tower(self.drug_bank[drug_idx])
        z = torch.cat([hc, hd, hc * hd], dim=-1)   # Hadamard term = diagonal bilinear
        return self.head(z).squeeze(-1)

    def forward(self, cell_idx, drug_idx, offset):
        # offset stays fp32; only the towers run in bf16.
        return offset + self.residual(cell_idx, drug_idx).float()


# ----------------------------------------------------------------------------
# 5. Data
# ----------------------------------------------------------------------------
@dataclass
class Dataset:
    cell: np.ndarray          # int64 pair -> cell index
    drug: np.ndarray          # int64 pair -> drug index
    y: np.ndarray             # float32 response (AUC/AAC preferred over ln IC50)
    cell_feat: np.ndarray     # (n_cells, Dc) float32
    drug_feat: np.ndarray     # (n_drugs, Dd) float32
    smiles: list[str] | None = None


def load_synthetic(n_cells=420, n_drugs=260, density=0.75, d_cell=256, d_drug=192,
                   seed=0, interaction=0.45) -> Dataset:
    """Ground truth = mean effects + a known low-rank interaction + noise.

    Lets us verify the machinery end to end: a correct implementation should
    beat the naive floor here, because a real interaction term exists by
    construction. If it cannot beat the floor on this, the bug is ours.
    """
    rng = np.random.default_rng(seed)
    cell_feat = rng.standard_normal((n_cells, d_cell)).astype(np.float32)
    drug_feat = rng.standard_normal((n_drugs, d_drug)).astype(np.float32)
    a = rng.standard_normal(n_cells).astype(np.float32) * 0.35
    b = rng.standard_normal(n_drugs).astype(np.float32) * 1.10   # drug effect dominates, as in real data
    rank = 8
    Uc = rng.standard_normal((d_cell, rank)).astype(np.float32) / math.sqrt(d_cell)
    Ud = rng.standard_normal((d_drug, rank)).astype(np.float32) / math.sqrt(d_drug)
    Zc, Zd = cell_feat @ Uc, drug_feat @ Ud

    n_pairs = int(n_cells * n_drugs * density)
    flat = rng.choice(n_cells * n_drugs, size=n_pairs, replace=False)
    cell, drug = flat // n_drugs, flat % n_drugs
    inter = (Zc[cell] * Zd[drug]).sum(1)
    inter = inter / (inter.std() + 1e-8) * interaction
    y = 2.0 + a[cell] + b[drug] + inter + rng.standard_normal(n_pairs).astype(np.float32) * 0.25
    return Dataset(cell.astype(np.int64), drug.astype(np.int64), y.astype(np.float32),
                   cell_feat, drug_feat, None)


def writable(a: np.ndarray) -> np.ndarray:
    """Return a contiguous, writable copy of `a` when it is not already one.

    pandas 2's copy-on-write hands back read-only views from .to_numpy(), and
    torch.as_tensor on a read-only array warns that writing to the tensor is
    undefined behaviour. We never write to these tensors, but the warning is
    noise that hides real ones -- so copy at the boundary instead of muting it.
    """
    a = np.ascontiguousarray(a)
    return a if a.flags.writeable else a.copy()


def load_real(pairs: Path, cell_feat: Path, drug_feat: Path, target: str) -> Dataset:
    import pandas as pd
    df = pd.read_parquet(pairs) if pairs.suffix == ".parquet" else pd.read_csv(pairs)
    for col in ("cell_id", "drug_id", target):
        if col not in df.columns:
            raise SystemExit(f"{pairs}: missing column {col!r}; has {list(df.columns)}")
    cz = np.load(cell_feat, allow_pickle=True)
    dz = np.load(drug_feat, allow_pickle=True)
    cell_ids = [str(x) for x in cz["ids"]]
    drug_ids = [str(x) for x in dz["ids"]]
    cmap = {k: i for i, k in enumerate(cell_ids)}
    dmap = {k: i for i, k in enumerate(drug_ids)}

    df["cell_id"] = df["cell_id"].astype(str)
    df["drug_id"] = df["drug_id"].astype(str)
    keep = df["cell_id"].isin(cmap) & df["drug_id"].isin(dmap) & df[target].notna()
    dropped = int((~keep).sum())
    if dropped:
        print(f"[data] dropped {dropped:,} pairs with no features or no label")
    df = df[keep]
    smiles = [str(s) for s in dz["smiles"]] if "smiles" in dz.files else None
    return Dataset(
        writable(df["cell_id"].map(cmap).to_numpy(np.int64)),
        writable(df["drug_id"].map(dmap).to_numpy(np.int64)),
        writable(df[target].to_numpy(np.float32)),
        writable(cz["X"].astype(np.float32)),
        writable(dz["X"].astype(np.float32)),
        smiles,
    )


# ----------------------------------------------------------------------------
# 6. Train
# ----------------------------------------------------------------------------
def main() -> int:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--synthetic", action="store_true", help="run on simulated data")
    p.add_argument("--pairs", type=Path)
    p.add_argument("--cell-feat", type=Path, help="npz with X (n_cells,Dc) and ids")
    p.add_argument("--drug-feat", type=Path, help="npz with X (n_drugs,Dd), ids, optional smiles")
    p.add_argument("--target", default="auc", help="label column (AUC/AAC preferred)")
    p.add_argument("--test-mode", default="LDO", choices=["LPO", "LCO", "LDO"])
    p.add_argument("--scaffold-ldo", action="store_true",
                   help="group drugs by Bemis-Murcko scaffold before the LDO split")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--epochs", type=int, default=200)
    p.add_argument("--batch-size", type=int, default=4096)
    p.add_argument("--lr", type=float, default=1e-3)
    p.add_argument("--weight-decay", type=float, default=1e-2)
    p.add_argument("--d-emb", type=int, default=128)
    p.add_argument("--d-hidden", type=int, default=512)
    p.add_argument("--dropout", type=float, default=0.2)
    p.add_argument("--shrinkage", type=float, default=5.0, help="lambda for mean effects")
    p.add_argument("--patience", type=int, default=25)
    p.add_argument("--precision", default="bf16", choices=["bf16", "fp32"])
    p.add_argument("--out", type=Path, default=Path(os.environ.get("DRP_ROOT", str(Path.home() / "drp"))) / "results" / "meanfx")
    args = p.parse_args()

    if not args.synthetic and not (args.pairs and args.cell_feat and args.drug_feat):
        p.error("give --synthetic, or all of --pairs --cell-feat --drug-feat")

    torch.manual_seed(args.seed)
    np.random.seed(args.seed)
    dev = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    if dev.type == "cuda":
        print(f"[gpu] {torch.cuda.get_device_name(0)}  cap={torch.cuda.get_device_capability(0)}  "
              f"bf16={torch.cuda.is_bf16_supported()}")
    if args.precision == "bf16" and dev.type == "cuda" and not torch.cuda.is_bf16_supported():
        print("[warn] bf16 unsupported here -- falling back to fp32")
        args.precision = "fp32"

    ds = (load_synthetic(seed=args.seed) if args.synthetic
          else load_real(args.pairs, args.cell_feat, args.drug_feat, args.target))
    n_cells, n_drugs = ds.cell_feat.shape[0], ds.drug_feat.shape[0]
    print(f"[data] {len(ds.y):,} pairs | {n_cells:,} cell lines x {n_drugs:,} drugs | "
          f"cell_dim={ds.cell_feat.shape[1]} drug_dim={ds.drug_feat.shape[1]}")

    # ---- split -----------------------------------------------------------
    split_key = ds.drug
    if args.test_mode == "LDO" and args.scaffold_ldo:
        if ds.smiles is None:
            print("[warn] --scaffold-ldo needs SMILES in the drug npz; using plain LDO")
        else:
            groups = scaffold_groups(ds.smiles)
            print(f"[split] {len(set(groups.tolist()))} scaffolds over {n_drugs} drugs")
            split_key = groups[ds.drug]
    tr, va, te = make_split(ds.cell, split_key, args.test_mode, args.seed)
    print(f"[split] {args.test_mode}: train={len(tr):,} val={len(va):,} test={len(te):,}")

    # ---- mean effects: TRAIN ONLY ---------------------------------------
    me = MeanEffects.fit(ds.y[tr], ds.cell[tr], ds.drug[tr], n_cells, n_drugs, lam=args.shrinkage)
    off = {k: me.offset(ds.cell[i], ds.drug[i]) for k, i in (("train", tr), ("val", va), ("test", te))}
    seen_c = (np.bincount(ds.cell[tr], minlength=n_cells) > 0)[ds.cell[te]].mean()
    seen_d = (np.bincount(ds.drug[tr], minlength=n_drugs) > 0)[ds.drug[te]].mean()
    print(f"[offset] test rows whose cell line was seen in train: {seen_c:5.1%} | drug seen: {seen_d:5.1%}")

    naive = {k: evaluate(ds.y[i], off[k], ds.cell[i], ds.drug[i])
             for k, i in (("val", va), ("test", te))}
    print(f"[naive ] TEST rmse={naive['test']['rmse']:.4f} "
          f"per_drug_r={naive['test']['per_drug_pearson']:.4f} "
          f"per_cell_r={naive['test']['per_cell_pearson']:.4f}   <-- the floor to beat")

    # ---- everything onto the GPU (187 GB host RAM, tiny tensors) ---------
    T = lambda x, dt: torch.as_tensor(x, dtype=dt, device=dev)  # noqa: E731
    idx = {k: T(v, torch.long) for k, v in (("train", tr), ("val", va), ("test", te))}
    cell_t, drug_t, y_t = T(ds.cell, torch.long), T(ds.drug, torch.long), T(ds.y, torch.float32)
    off_t = {k: T(v, torch.float32) for k, v in off.items()}

    model = MeanEffectsTwoTower(ds.cell_feat, ds.drug_feat,
                                args.d_emb, args.d_hidden, args.dropout).to(dev)
    n_par = sum(p_.numel() for p_ in model.parameters() if p_.requires_grad)
    print(f"[model] {n_par:,} trainable parameters, precision={args.precision}")

    decay, no_decay = [], []
    for name, prm in model.named_parameters():
        (no_decay if prm.ndim <= 1 else decay).append(prm)
    opt = torch.optim.AdamW(
        [{"params": decay, "weight_decay": args.weight_decay},
         {"params": no_decay, "weight_decay": 0.0}], lr=args.lr, betas=(0.9, 0.95))
    n_steps = max(1, math.ceil(len(tr) / args.batch_size)) * args.epochs
    warmup = max(1, int(0.03 * n_steps))
    sched = torch.optim.lr_scheduler.LambdaLR(
        opt, lambda s: (s + 1) / warmup if s < warmup
        else 0.5 * (1 + math.cos(math.pi * (s - warmup) / max(1, n_steps - warmup))))
    amp = dict(device_type=dev.type, dtype=torch.bfloat16,
               enabled=(args.precision == "bf16" and dev.type == "cuda"))
    # No GradScaler: bf16 keeps fp32's exponent range, so there is nothing to scale.
    loss_fn = nn.MSELoss()

    @torch.no_grad()
    def infer(key: str) -> np.ndarray:
        model.eval()
        ii = idx[key]
        out = torch.empty(len(ii), device=dev, dtype=torch.float32)
        for s in range(0, len(ii), 65536):
            sl = slice(s, min(s + 65536, len(ii)))
            with torch.autocast(**amp):
                out[sl] = model(cell_t[ii[sl]], drug_t[ii[sl]], off_t[key][sl])
        return out.cpu().numpy()

    best = {"val_rmse": float("inf"), "epoch": -1, "state": None}
    hist, t0, bad = [], time.time(), 0

    for ep in range(1, args.epochs + 1):
        model.train()
        perm = torch.randperm(len(tr), device=dev)
        tot, seen = 0.0, 0
        for s in range(0, len(perm), args.batch_size):
            sel = perm[s:s + args.batch_size]
            rows = idx["train"][sel]
            with torch.autocast(**amp):
                pred = model(cell_t[rows], drug_t[rows], off_t["train"][sel])
                loss = loss_fn(pred, y_t[rows])
            opt.zero_grad(set_to_none=True)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
            opt.step()
            sched.step()
            tot += loss.item() * len(sel)
            seen += len(sel)

        val_pred = infer("val")
        vm = evaluate(ds.y[va], val_pred, ds.cell[va], ds.drug[va])
        # res_rms = ||f_theta||: how much interaction the net actually uses.
        res_rms = float(np.sqrt(np.mean((val_pred - off["val"]) ** 2)))
        hist.append({"epoch": ep, "train_mse": tot / max(1, seen), **vm, "res_rms": res_rms})

        if vm["rmse"] < best["val_rmse"] - 1e-5:
            best = {"val_rmse": vm["rmse"], "epoch": ep,
                    "state": {k: v.detach().clone() for k, v in model.state_dict().items()}}
            bad = 0
        else:
            bad += 1

        if ep % 5 == 0 or ep == 1:
            print(f"  ep{ep:4d} train_mse={tot / max(1, seen):.4f} "
                  f"val_rmse={vm['rmse']:.4f} (naive {naive['val']['rmse']:.4f}) "
                  f"val_drug_r={vm['per_drug_pearson']:.4f} res_rms={res_rms:.4f}")
        if bad >= args.patience:
            print(f"  early stop at epoch {ep} (best {best['epoch']})")
            break

    if best["state"] is not None:
        model.load_state_dict(best["state"])
    test_pred = infer("test")
    tm = evaluate(ds.y[te], test_pred, ds.cell[te], ds.drug[te])
    test_res_rms = float(np.sqrt(np.mean((test_pred - off["test"]) ** 2)))

    # Per-row test predictions, for the paired bootstrap in 08. Comparing the
    # model to its own naive floor is only meaningful on the SAME test rows, so
    # both predictions and their keys are kept together.
    preds = {
        "y": ds.y[te].astype(np.float32),
        "naive": off["test"].astype(np.float32),
        "model": test_pred.astype(np.float32),
        "cell": ds.cell[te].astype(np.int64),
        "drug": ds.drug[te].astype(np.int64),
    }

    print("\n" + "=" * 74)
    print(f"{args.test_mode} test results   (best epoch {best['epoch']}, "
          f"{time.time() - t0:.0f}s)")
    print("=" * 74)
    print(f"{'metric':24s} {'naive floor':>14s} {'mean-effects+NN':>16s} {'delta':>10s}")
    for k in ("rmse", "mae", "per_drug_pearson", "per_drug_spearman",
              "per_cell_pearson", "per_cell_spearman", "pooled_pearson"):
        nv, mv = naive["test"][k], tm[k]
        better = (mv < nv) if k in ("rmse", "mae") else (mv > nv)
        mark = "+" if better else "-"
        print(f"{k:24s} {nv:14.4f} {mv:16.4f} {mark}{abs(mv - nv):9.4f}")
    print(f"\ninteraction magnitude ||f_theta|| (test): {test_res_rms:.4f}")
    if test_res_rms < 0.01:
        print("  -> the network collapsed to the naive predictor: no interaction learned.")
    print("\nThis is one seed on one split. Before claiming anything: repeat over >=10 seeds,"
          "\ncompare against the tuned LightGBM from 02_baselines.sh, and test significance"
          "\nwith a paired bootstrap. Small gaps are not wins (DrEval, IMPROVE).")

    args.out.mkdir(parents=True, exist_ok=True)
    tag = f"{args.test_mode}_seed{args.seed}" + ("_synth" if args.synthetic else "")
    rec = {"config": {k: (str(v) if isinstance(v, Path) else v) for k, v in vars(args).items()},
           "mean_effects": {"mu": me.mu, "lam": me.lam},
           "test_seen_fraction": {"cell": float(seen_c), "drug": float(seen_d)},
           "naive": naive, "model_test": tm, "test_res_rms": test_res_rms,
           "best_epoch": best["epoch"], "n_params": n_par, "history": hist}
    (args.out / f"meanfx_{tag}.json").write_text(json.dumps(rec, indent=2))
    np.savez_compressed(args.out / f"preds_{tag}.npz", **preds)
    torch.save({"state_dict": model.state_dict(), "mean_effects": asdict(me)},
               args.out / f"meanfx_{tag}.pt")
    print(f"\nwrote {args.out / f'meanfx_{tag}.json'}")
    print(f"wrote {args.out / f'preds_{tag}.npz'}  ({len(preds['y']):,} test rows)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
