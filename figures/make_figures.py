#!/usr/bin/env python3
"""Manuscript figures, redrawn from the CSVs shipped in this directory.

    python figures/make_figures.py        # needs matplotlib, pandas (numpy)

Inputs (all in figures/):
  fig2_residual_data.csv   per-seed interaction norm and best validation epoch
  fig3_figS1_models.csv    8 models x 5 directions: relative RMSE gap + drug CI
  fig3a_absolute.csv       GDSC2->GDSC1 transferred/local floor and best-model RMSE
  fig1b_overlap_data.csv   per-seed seen-drug delta RMSE (overlap kept)

Outputs (vector PDF + 300 dpi PNG, IEEE two-column width):
  Fig. 1  fig1_eval_overlap        (a) evaluation rows and two baselines (schematic)
                                   (b) seen-drug delta RMSE before/after overlap removal
  Fig. 2  fig2_interaction_norm    (a) RMS of the residual interaction output
                                   (b) best validation epoch
  Fig. 3  fig3_localfloor          (a) two baselines on identical evaluation rows (bars)
                                   (b-d) relative RMSE gap, scale-matched transfers
  Supp.   figS1_scale_diagnostics  (a-b) scale-mismatch diagnostic, two directions

Best-model margins are hard-asserted against the published Table 4 values. The
schematic (Fig. 1a) carries no plotted data. The script never writes outside
figures/. Figure/number provenance: 03_manuscript/figures/figure_map.md.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

HERE = Path(__file__).resolve().parent
OUT = HERE
# All figure inputs are the CSVs shipped beside this script (no server data
# needed).  The CSVs were derived once from the bootstrap outputs; see
# docs/REPRODUCE.md and 03_manuscript/figures/figure_map.md for provenance.

FULL_W = 7.16   # IEEE full (two-column) width, inches
COL_W = 3.5

plt.rcParams.update({
    "font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8,
    "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "legend.fontsize": 7,
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
    "axes.unicode_minus": True,   # tick labels use U+2212, not a hyphen
})

MINUS = "−"   # Unicode minus

# Okabe-Ito colour-blind-safe palette
CB = {"blue": "#0072B2", "orange": "#E69F00", "green": "#009E73",
      "vermillion": "#D55E00", "sky": "#56B4E9", "purple": "#CC79A7",
      "grey": "#8C8C8C", "black": "#000000"}


def num(v, fmt):
    """Format a number with a Unicode minus sign in any text label."""
    return format(v, fmt).replace("-", MINUS)


def die(msg):
    print("\n*** CHECK FAILED ***\n" + msg, file=sys.stderr)
    sys.exit(1)


def approx(a, b, tol):
    return abs(a - b) <= tol


# =========================================================================== #
# Shared data: all 8 models x 5 directions from the local-floor bootstrap JSON
# =========================================================================== #
DIRS = [
    ("CTRPv2_to_CCLE.json", "CTRPv2 → CCLE"),
    ("CTRPv2_to_GDSC1.json", "CTRPv2 → GDSC1"),
    ("CTRPv2_to_GDSC2.json", "CTRPv2 → GDSC2"),
    ("GDSC1_to_GDSC2.json", "GDSC1 → GDSC2"),
    ("GDSC2_to_GDSC1.json", "GDSC2 → GDSC1"),
]
EXPECT_BEST = {  # Table 8 "vs. local floor" best-model margins (%)
    "CTRPv2 → CCLE": 29.2, "CTRPv2 → GDSC1": 49.4,
    "CTRPv2 → GDSC2": 51.6, "GDSC1 → GDSC2": 59.6,
    "GDSC2 → GDSC1": 53.3,
}
FEATURE_MODELS = {"GradientBoosting", "RandomForest",
                  "MultiViewLightGBM", "MultiViewXGBoost"}
MODEL_ORDER = [
    ("NaiveMeanEffectsPredictor", "Mean effects"),
    ("NaiveDrugMeanPredictor", "Drug mean"),
    ("NaiveTissueDrugMeanPredictor", "Tissue x drug mean"),
    ("NaiveCellLineMeanPredictor", "Cell-line mean"),
    ("GradientBoosting", "GradientBoosting"),
    ("RandomForest", "RandomForest"),
    ("MultiViewLightGBM", "MultiView LightGBM"),
    ("MultiViewXGBoost", "MultiView XGBoost"),
]


def load_models():
    """All 8 models x 5 directions (relative RMSE gap + drug-cluster CI) from
    fig3_figS1_models.csv, and the Fig. 3a absolute RMSE bars from
    fig3a_absolute.csv.  Best-model margins are validated against Table 4."""
    dfm = pd.read_csv(HERE / "fig3_figS1_models.csv")
    for col in ("is_best", "scale_mismatch_direction", "feature_model_invalidated"):
        dfm[col] = dfm[col].astype(bool)
    for _, label in DIRS:
        if label not in set(dfm.direction):
            die(f"direction {label!r} missing from fig3_figS1_models.csv")
        best = dfm[(dfm.direction == label) & dfm.is_best]
        if len(best) != 1:
            die(f"{label}: expected exactly one best model, got {len(best)}")
        bestpct = float(best.iloc[0].rel_pct)
        if not approx(bestpct, EXPECT_BEST[label], 0.1):
            die(f"{label}: best = {bestpct:.1f}%, Table 4 {EXPECT_BEST[label]}%")
    bars = pd.read_csv(HERE / "fig3a_absolute.csv")
    meta = {}
    for d, g in bars.groupby("direction"):
        q = dict(zip(g.quantity, g.rmse))
        meta[d] = {"transferred_floor": float(q["transferred_floor"]),
                   "local_floor": float(q["local_floor"]),
                   "best_rmse": float(q["best_transferred_model"]),
                   "mean_rows": 230460}
    return dfm, meta


# =========================================================================== #
# Figure 1a  -- evaluation rows and two baselines (schematic, no plotted data)
# =========================================================================== #
def box(ax, x, y, w, h, text, fc, ec, fs=7.0, lw=0.9, tc="black"):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.006,rounding_size=0.02",
                                linewidth=lw, edgecolor=ec, facecolor=fc, zorder=2))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center",
            fontsize=fs, color=tc, zorder=3, linespacing=1.15)


def arrow(ax, x0, y0, x1, y1, color="black", lw=1.0):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>",
                                 mutation_scale=9, linewidth=lw, color=color, zorder=1))


def draw_fig1a(ax):
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")
    fs = 6.4
    # vertical flow (fills the panel; short labels so nothing overflows)
    box(ax, 0.06, 0.875, 0.88, 0.115,
        "Scored target-study (cell line, drug) pairs", "#EAF2F8", CB["blue"], fs=fs)
    arrow(ax, 0.50, 0.875, 0.50, 0.815, CB["orange"], 1.2)
    ax.text(0.52, 0.845, "remove training-overlap pairs", fontsize=5.8,
            color=CB["orange"], ha="left", va="center")
    box(ax, 0.06, 0.685, 0.88, 0.115,
        "Common rows scored by every model", "#E7F6F1", CB["green"], fs=fs)
    # three quantities evaluated on the SAME rows (short, <=4 lines each)
    cols = [(0.055, CB["blue"], "#EAF2F8", "Transferred\nmodel",
             "trained on\nsource study"),
            (0.375, CB["grey"], "#F2F2F2", "Transferred\nfloor",
             "source-study\nmean table"),
            (0.695, CB["purple"], "#FBEBF2", "Target-study\nlocal floor",
             "out-of-fold fit,\neval fold held out")]
    cw = 0.25
    for x, ec, fc, head, sub in cols:
        box(ax, x, 0.335, cw, 0.235, head + "\n" + sub, fc, ec, fs=5.9)
        arrow(ax, 0.50, 0.685, x + cw / 2, 0.575, CB["green"], 0.8)
        arrow(ax, x + cw / 2, 0.335, x + cw / 2, 0.18, CB["black"], 0.8)
    box(ax, 0.12, 0.03, 0.76, 0.14,
        "Compared on identical evaluation rows", "#FFFFFF", CB["black"], fs=6.8, lw=1.1)
    ax.set_title("(a)  Evaluation rows and two baselines", loc="left", fontsize=9)


# =========================================================================== #
# Figure 1b  -- seen-drug delta RMSE before / after training-overlap removal
#   Source: 06_server/logs/xsboot.log  (before: per-seed, 106,248 rows)
#           06_server/logs/xsboot2.log (after:  aggregate mean/SD only)
#   Axis = model RMSE minus transferred floor (negative favours the model).
# =========================================================================== #
# per-seed seen-drug RMSE delta, overlap pairs KEPT (xsboot.log, pre-nz, seeds 0-9)
FIG1B_BEFORE_SEEDS = [-0.0031, -0.0027, -0.0032, -0.0027, -0.0022,
                      -0.0023, -0.0010, -0.0017, -0.0021, -0.0026]
FIG1B_BEFORE_MEAN, FIG1B_BEFORE_SD = -0.0024, 0.0007      # xsboot.log summary
FIG1B_AFTER_MEAN, FIG1B_AFTER_SD = -0.0003, 0.0007        # xsboot2.log summary (aggregate only)
FIG1B_AFTER_PER_SEED = None                               # not in the log
FIG1B_ROWS_BEFORE = 106248
FIG1B_PAIRS_REMOVED = 71961                               # mean overlap pairs/seed


def draw_fig1b(ax):
    # sanity: the printed means match the stored per-seed mean we plot
    if not approx(float(np.mean(FIG1B_BEFORE_SEEDS)), FIG1B_BEFORE_MEAN, 6e-5):
        die(f"Fig1b before mean {np.mean(FIG1B_BEFORE_SEEDS):.5f} != {FIG1B_BEFORE_MEAN}")
    rng = np.random.default_rng(1)
    ax.axhline(0, color="black", lw=0.9, zorder=1)
    # 0-line label on the LEFT, clear of the data/error bars
    ax.text(-0.55, 0.00006, "transferred floor (0)", fontsize=6.2, color="0.35",
            ha="left", va="bottom")

    x0, x1 = 0, 1
    # before: 10 seed points + mean (diamond) with +/- SD
    jit = (rng.random(len(FIG1B_BEFORE_SEEDS)) - 0.5) * 0.28
    ax.scatter(x0 + jit, FIG1B_BEFORE_SEEDS, s=20, facecolor=CB["blue"],
               edgecolor="white", linewidth=0.4, marker="o", alpha=0.8, zorder=3)
    ax.errorbar([x0], [FIG1B_BEFORE_MEAN], yerr=[FIG1B_BEFORE_SD], fmt="D",
                color="black", markersize=6, markeredgecolor="white",
                markeredgewidth=0.4, capsize=3.5, elinewidth=1.1, zorder=5)
    ax.annotate(num(FIG1B_BEFORE_MEAN, ".4f"), (x0 - 0.33, FIG1B_BEFORE_MEAN),
                ha="right", va="center", fontsize=7, fontweight="bold")
    # after: mean (diamond) with +/- SD (per-seed raw not in the log)
    ax.errorbar([x1], [FIG1B_AFTER_MEAN], yerr=[FIG1B_AFTER_SD], fmt="D",
                color="black", markersize=6, markeredgecolor="white",
                markeredgewidth=0.4, capsize=3.5, elinewidth=1.1, zorder=5)
    ax.annotate(num(FIG1B_AFTER_MEAN, ".4f"), (x1 + 0.12, FIG1B_AFTER_MEAN),
                ha="left", va="center", fontsize=7, fontweight="bold")

    ax.set_xticks([0, 1])
    ax.set_xticklabels(["Overlap\nkept", "Overlap\nremoved"], fontsize=7.2)
    ax.set_xlim(-0.75, 1.7)
    ax.set_ylabel("Model RMSE minus transferred floor")
    ax.set_ylim(-0.0040, 0.0008)
    ax.yaxis.set_major_locator(matplotlib.ticker.MultipleLocator(0.001))
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title("(b)  Training-pair overlap", loc="left", fontsize=9)
    h = [Line2D([0], [0], marker="o", color="w", markerfacecolor=CB["blue"],
                markeredgecolor=CB["blue"], markersize=5, label="per-seed (10 seeds)"),
         Line2D([0], [0], marker="D", color="w", markerfacecolor="black",
                markeredgecolor="black", markersize=5, label="mean ± SD")]
    ax.legend(handles=h, frameon=False, fontsize=6.2, loc="lower right",
              handletextpad=0.3, labelspacing=0.25)


def make_fig1():
    fig = plt.figure(figsize=(FULL_W, 3.0))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.25, 1.0], wspace=0.30)
    draw_fig1a(fig.add_subplot(gs[0, 0]))
    draw_fig1b(fig.add_subplot(gs[0, 1]))
    fig.subplots_adjust(bottom=0.14, top=0.9)
    fig.savefig(OUT / "fig1_eval_overlap.pdf")
    fig.savefig(OUT / "fig1_eval_overlap.png", dpi=300)
    plt.close(fig)
    print("  Fig 1  wrote fig1_eval_overlap.{pdf,png}  (1a schematic, 1b overlap)")


# =========================================================================== #
# Figure 2  -- residual output magnitude (a) and best validation epoch (b)
#   = original Fig. 1 with the axis names the guide requests.
# =========================================================================== #
FIG2_SPLITS = [("LPO", "stepc_GDSC2_nz_LPO", CB["blue"], "o"),
               ("LCO", "stepc_GDSC2_nz_LCO", CB["orange"], "s"),
               ("LDO", "stepc_GDSC2_nz_LDO_scaffold", CB["green"], "^")]
FIG2_EXPECT = {"LPO": {"norm": 0.0782, "epoch": 70},
               "LCO": {"norm": 0.0528, "epoch": 10},
               "LDO": {"norm": 0.0152, "epoch": 1}}
FIG2_XLABEL = {"LPO": "LPO", "LCO": "LCO", "LDO": "LDO\n(scaffold)"}


def load_residual():
    """Per-seed interaction norm and best validation epoch (Fig. 2) from
    fig2_residual_data.csv."""
    return pd.read_csv(HERE / "fig2_residual_data.csv")


def make_fig2(df):
    for mode, *_ in FIG2_SPLITS:
        sub = df[df.split == mode]
        mn, med = sub.interaction_norm.mean(), float(np.median(sub.best_epoch))
        e = FIG2_EXPECT[mode]
        if not approx(mn, e["norm"], 5e-4):
            die(f"Fig2 {mode}: mean||f||={mn:.4f} vs {e['norm']}")
        if not approx(med, e["epoch"], 0.5):
            die(f"Fig2 {mode}: median epoch={med:g} vs {e['epoch']}")
        print(f"  Fig 2  {mode:3s}: RMS={mn:.4f} (T4 {e['norm']}), "
              f"median epoch={med:g} (T4 {e['epoch']})  OK")
    rng = np.random.default_rng(0)
    fig, (axL, axR) = plt.subplots(1, 2, figsize=(FULL_W, 2.7))
    xs = {m: i for i, (m, *_) in enumerate(FIG2_SPLITS)}
    for mode, _, color, marker in FIG2_SPLITS:
        sub = df[df.split == mode]; x = xs[mode]
        jit = (rng.random(len(sub)) - 0.5) * 0.28
        axL.scatter(x + jit, sub.interaction_norm, s=18, facecolor=color,
                    edgecolor="white", linewidth=0.4, alpha=0.85, marker=marker, zorder=3)
        m = sub.interaction_norm.mean()
        axL.plot([x - 0.28, x + 0.28], [m, m], color="black", lw=1.6, zorder=4)
        axL.annotate(f"{m:.4f}", (x + 0.30, m), textcoords="offset points",
                     xytext=(2, 0), ha="left", va="center", fontsize=7, fontweight="bold")
        axR.scatter(x + jit, sub.best_epoch, s=18, facecolor=color,
                    edgecolor="white", linewidth=0.4, alpha=0.85, marker=marker, zorder=3)
        med = float(np.median(sub.best_epoch))
        axR.plot([x - 0.28, x + 0.28], [med, med], color="black", lw=1.6, zorder=4)
        axR.annotate(f"median {med:g}", (x + 0.30, med), textcoords="offset points",
                     xytext=(2, 0), ha="left", va="center", fontsize=7, fontweight="bold")
    for ax in (axL, axR):
        ax.set_xticks(list(xs.values()))
        ax.set_xticklabels([FIG2_XLABEL[m] for m, *_ in FIG2_SPLITS])
        ax.set_xlim(-0.6, len(FIG2_SPLITS) - 0.1)
        ax.spines[["top", "right"]].set_visible(False); ax.margins(x=0.05)
    axL.set_ylabel("RMS of the residual interaction output")
    axL.set_title("(a)  Residual output magnitude", loc="left"); axL.set_ylim(0, None)
    axR.set_yscale("log")
    axR.set_ylabel("Best validation epoch")
    axR.set_title("(b)  Epochs to convergence", loc="left")
    axR.yaxis.set_major_locator(matplotlib.ticker.FixedLocator([1, 10, 100]))
    axR.yaxis.set_major_formatter(matplotlib.ticker.FixedFormatter(["1", "10", "100"]))
    axR.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); axR.set_ylim(0.8, None)
    fig.tight_layout()
    fig.savefig(OUT / "fig2_interaction_norm.pdf")
    fig.savefig(OUT / "fig2_interaction_norm.png", dpi=300)
    plt.close(fig)


# =========================================================================== #
# Figure 3  -- (a) two baselines on identical rows (bars, GDSC2 -> GDSC1)
#              (b-d) relative RMSE gap, three scale-matched transfer directions
# =========================================================================== #
FIG3_DIRS = ["CTRPv2 → CCLE", "GDSC2 → GDSC1", "GDSC1 → GDSC2"]
FIG3_PANEL = {"CTRPv2 → CCLE": "(b)", "GDSC2 → GDSC1": "(c)",
              "GDSC1 → GDSC2": "(d)"}


def forest_panel(ax, df_dir, title, xlim, show_ylabels, grey_features=False):
    """One direction: 8 models, relative RMSE gap (%) with drug-cluster CI."""
    ax.axvline(0, color="black", lw=0.8, zorder=1)
    order = [m for m, _ in MODEL_ORDER]
    ys = {m: len(order) - 1 - i for i, m in enumerate(order)}  # top-to-bottom
    for _, r in df_dir.iterrows():
        yy = ys[r.model]
        feat = r.model_family == "feature-using"
        marker = "^" if feat else "o"
        invalid = grey_features and feat
        if invalid:
            color, face, ls, z, alpha = CB["grey"], "none", (0, (2, 1.5)), 2, 0.9
        elif r.is_best:
            color, face, ls, z, alpha = CB["vermillion"], CB["vermillion"], "-", 5, 1.0
        else:
            color, face, ls, z, alpha = CB["blue"], CB["blue"], "-", 3, 0.95
        ax.plot([r.ci_drug_lo_pct, r.ci_drug_hi_pct], [yy, yy], color=color,
                lw=1.0 if not invalid else 0.9, linestyle=ls, alpha=alpha, zorder=z)
        ms = 6.5 if r.is_best else 5.0
        ax.scatter([r.rel_pct], [yy], marker=marker, s=ms * ms, facecolor=face,
                   edgecolor=color, linewidth=1.0, zorder=z + 1, alpha=alpha)
        if r.is_best:
            ax.annotate(f"+{r.rel_pct:.1f}%", (r.ci_drug_hi_pct, yy),
                        textcoords="offset points", xytext=(3, 0), va="center",
                        ha="left", fontsize=6.2, fontweight="bold",
                        color=CB["vermillion"], zorder=10)
    ax.set_yticks(list(ys.values()))
    if show_ylabels:
        ax.set_yticklabels([disp for _, disp in MODEL_ORDER], fontsize=6.6)
    else:
        ax.set_yticklabels([])
    ax.tick_params(axis="y", length=0)
    ax.set_ylim(-0.7, len(order) - 0.3)
    ax.set_xlim(*xlim)
    # hide the left spine so it does not double up with the 0% reference line
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.set_title(f"{title}", loc="left", fontsize=8)


def make_fig3(meta, dfm):
    # ---- (a) absolute RMSE bars for GDSC2 -> GDSC1 -----------------------
    d = "GDSC2 → GDSC1"
    tf, lf = meta[d]["transferred_floor"], meta[d]["local_floor"]
    bm_rmse = meta[d]["best_rmse"]
    rel_vs_tf = (bm_rmse - tf) / tf * 100.0
    rel_vs_lf = (bm_rmse - lf) / lf * 100.0
    # guide: -1.63% vs transferred floor, +53.3% vs local floor
    if not approx(rel_vs_tf, -1.63, 0.05):
        die(f"Fig3a vs transferred floor = {rel_vs_tf:.2f}% (expect -1.63%)")
    if not approx(rel_vs_lf, 53.3, 0.1):
        die(f"Fig3a vs local floor = {rel_vs_lf:.2f}% (expect +53.3%)")
    print(f"  Fig 3a GDSC2->GDSC1: XGB {bm_rmse:.4f}, transferred {tf:.4f}, "
          f"local {lf:.4f}; vs transferred {rel_vs_tf:+.2f}%, vs local {rel_vs_lf:+.1f}%  OK")

    fig = plt.figure(figsize=(FULL_W, 5.3))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.0, 2.1], hspace=0.55, wspace=0.12)
    axa = fig.add_subplot(gs[0, :])

    bars = [("Transferred floor\n(source-study table)", tf, CB["grey"]),
            ("MultiView XGBoost\n(transferred)", bm_rmse, CB["blue"]),
            ("Target-study\nlocal floor", lf, CB["purple"])]
    ypos = [2, 1, 0]
    for (lab, val, c), y in zip(bars, ypos):
        axa.barh(y, val, height=0.55, color=c, edgecolor="black", linewidth=0.5, zorder=3)
        axa.annotate(f"{val:.4f}", (val, y), textcoords="offset points",
                     xytext=(4, 0), va="center", ha="left", fontsize=7.5, fontweight="bold")
    axa.set_yticks(ypos)
    axa.set_yticklabels([b[0] for b in bars], fontsize=6.8)
    axa.set_xlim(0, 0.245)
    axa.set_xlabel("RMSE (lower is better)")
    axa.spines[["top", "right"]].set_visible(False)
    axa.set_title("(a)  Two baselines on identical evaluation rows   "
                  "GDSC2 → GDSC1, 230,460 rows per fold", loc="left", fontsize=8.3)
    # margin annotations placed in the clear gaps between bars (no CI here)
    axa.annotate(f"model vs transferred floor  {num(rel_vs_tf, '+.2f')}%  "
                 "(reported without a formal test)",
                 (0.5, 1.5), xycoords=("axes fraction", "data"), fontsize=6.3,
                 color=CB["blue"], ha="center", va="center")
    axa.annotate(f"model vs local floor  +{rel_vs_lf:.1f}%",
                 (0.5, 0.5), xycoords=("axes fraction", "data"), fontsize=6.3,
                 color=CB["purple"], ha="center", va="center")

    # ---- (b-d) three scale-matched directions, unified x scale ----------
    sub = dfm[dfm.direction.isin(FIG3_DIRS)]
    xlo = min(-5.0, sub.ci_drug_lo_pct.min() - 4)
    xhi = sub.ci_drug_hi_pct.max() + 12
    for j, dlab in enumerate(FIG3_DIRS):
        ax = fig.add_subplot(gs[1, j])
        forest_panel(ax, dfm[dfm.direction == dlab], f"{FIG3_PANEL[dlab]}  {dlab}",
                     (xlo, xhi), show_ylabels=(j == 0), grey_features=False)
        if j == 1:
            ax.set_xlabel("Relative RMSE gap to local floor (%)", fontsize=7.5)
    handles = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor=CB["blue"],
               markeredgecolor=CB["blue"], markersize=6, label="Naive baseline"),
        Line2D([0], [0], marker="^", color="w", markerfacecolor=CB["blue"],
               markeredgecolor=CB["blue"], markersize=6, label="Feature-using tree"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=CB["vermillion"],
               markeredgecolor=CB["vermillion"], markersize=6.5, label="Best transferred model"),
        Line2D([0], [0], color="black", lw=0.8, label="Local floor (0%)"),
    ]
    fig.legend(handles=handles, frameon=False, fontsize=6.8, loc="lower center",
               bbox_to_anchor=(0.5, -0.02), ncol=4, handletextpad=0.4, columnspacing=1.4)
    fig.savefig(OUT / "fig3_localfloor.pdf")
    fig.savefig(OUT / "fig3_localfloor.png", dpi=300)
    plt.close(fig)


# =========================================================================== #
# Supplementary Figure S1 -- scale-mismatch diagnostic (two directions)
# =========================================================================== #
FIGS1_DIRS = ["CTRPv2 → GDSC1", "CTRPv2 → GDSC2"]
FIGS1_PANEL = {"CTRPv2 → GDSC1": "(a)", "CTRPv2 → GDSC2": "(b)"}


def make_figS1(dfm):
    sub = dfm[dfm.direction.isin(FIGS1_DIRS)]
    xlo = min(-5.0, sub.ci_drug_lo_pct.min() - 4)
    xhi = sub.ci_drug_hi_pct.max() + 12
    fig, axes = plt.subplots(1, 2, figsize=(FULL_W, 3.0))
    for j, dlab in enumerate(FIGS1_DIRS):
        forest_panel(axes[j], dfm[dfm.direction == dlab],
                     f"{FIGS1_PANEL[dlab]}  {dlab}", (xlo, xhi),
                     show_ylabels=(j == 0), grey_features=True)
        axes[j].set_xlabel("Relative RMSE gap to local floor (%)", fontsize=7.5)
        # best valid model (NaiveDrugMean) must be highlighted in both
        best = dfm[(dfm.direction == dlab) & (dfm.is_best)].iloc[0]
        if best.model != "NaiveDrugMeanPredictor":
            die(f"S1 {dlab}: best valid model is {best.model}, expected NaiveDrugMean")
    handles = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor=CB["blue"],
               markeredgecolor=CB["blue"], markersize=6, label="Naive baseline (valid)"),
        Line2D([0], [0], marker="^", color="w", markerfacecolor="none",
               markeredgecolor=CB["grey"], markersize=6,
               label="Feature-using tree, scale-mismatch (invalid)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=CB["vermillion"],
               markeredgecolor=CB["vermillion"], markersize=6.5,
               label="Best valid model"),
        Line2D([0], [0], color="black", lw=0.8, label="Local floor (0%)"),
    ]
    fig.legend(handles=handles, frameon=False, fontsize=6.6, loc="lower center",
               bbox_to_anchor=(0.5, -0.06), ncol=2, handletextpad=0.4, columnspacing=1.4)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    fig.savefig(OUT / "figS1_scale_diagnostics.pdf")
    fig.savefig(OUT / "figS1_scale_diagnostics.png", dpi=300)
    plt.close(fig)
    print("  Fig S1 best valid model = NaiveDrugMean in both directions  OK")


# =========================================================================== #
def main():
    print("Figure inputs:", HERE)
    dfm, meta = load_models()

    print("\n[Fig 1]"); make_fig1()
    print("\n[Fig 2]"); make_fig2(load_residual())
    print("\n[Fig 3]"); make_fig3(meta, dfm)
    print("\n[Fig S1]"); make_figS1(dfm)

    print("\nAll checks passed. Wrote:")
    for f in ["fig1_eval_overlap.pdf", "fig1_eval_overlap.png",
              "fig2_interaction_norm.pdf", "fig2_interaction_norm.png",
              "fig3_localfloor.pdf", "fig3_localfloor.png",
              "figS1_scale_diagnostics.pdf", "figS1_scale_diagnostics.png"]:
        p = OUT / f
        print(f"  {f}  ({p.stat().st_size/1024:.1f} KB)")


if __name__ == "__main__":
    main()
