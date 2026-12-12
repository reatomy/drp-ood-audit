#!/usr/bin/env python3
"""Recompute the exact statistics the manuscript revision reports, from the raw
paired-bootstrap outputs (the "0.000 (rounded)" p-values made exact, the 87%
overlap-gain reduction, and the seed 0-9 subset of the scaffold-LDO column).

These are the numbers in 03_manuscript/prep/prof_fb_numbers.md. This script
recomputes them so the paper does not depend on a hand-transcribed value.

Usage
    python 29_exact_pvalues.py --self-test          # pure-function tests, no data
    python 29_exact_pvalues.py                       # recompute from the raw logs
                                                     # shipped in this repo's
                                                     # artifacts/ (the default)
    python 29_exact_pvalues.py --root /path/to/DRP  # or from a full workspace
                                                     # (04_results/, 06_server/)

Each input is looked up first at its path under --root and, failing that, by
basename, so the flat repo artifacts/ directory and a full DRP workspace both
work. Raw inputs are all plain text of the form
    --- seed N  (...) ---
      RMSE    naive A -> model B   Δ ±Z  95% CI [...]
      drug_r  naive A -> model B   Δ ±Z  95% CI [...]
multi-block files separate blocks with "===== <name>  (mode X) =====".

Exit code 0 if every recomputed value matches the published value, else 1.
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
# default: the raw text outputs shipped in this repo (scripts/ -> repo/artifacts)
DEFAULT_ROOT = HERE.parent / "artifacts"

SEED_RE = re.compile(r"^---\s*seed\s+(\d+)\b", re.M)
BLOCK_RE = re.compile(r"^=====\s*(\S+)\s", re.M)
# a metric line:  "  RMSE  naive 0.1 -> model 0.2   Δ -0.0031 95% CI ..."
DELTA_RE = r"^\s*%s\b[^\n]*?[ \t]Δ\s*([+-][0-9.]+)"


# --------------------------------------------------------------------------- #
# pure functions (unit-tested by --self-test)
# --------------------------------------------------------------------------- #
def exact_p(deltas):
    """One-sample two-sided t-test of the per-seed deltas against 0."""
    a = np.asarray(deltas, dtype=float)
    res = stats.ttest_1samp(a, 0.0)
    return float(a.mean()), float(res.statistic), float(res.pvalue)


def seed_deltas(text, metric):
    """{seed_int: delta_float} for a metric ('RMSE' or 'drug_r') in a block."""
    out = {}
    dre = re.compile(DELTA_RE % metric, re.M)
    # pair each 'seed N' header with the next metric delta after it
    seeds = [(m.start(), int(m.group(1))) for m in SEED_RE.finditer(text)]
    for i, (pos, sd) in enumerate(seeds):
        end = seeds[i + 1][0] if i + 1 < len(seeds) else len(text)
        m = dre.search(text, pos, end)
        if m:
            out[sd] = float(m.group(1))
    return out


def block(text, name):
    """Return the text of the named '===== name ... =====' block."""
    blocks = [(m.start(), m.group(1)) for m in BLOCK_RE.finditer(text)]
    for i, (pos, bn) in enumerate(blocks):
        if bn == name:
            end = blocks[i + 1][0] if i + 1 < len(blocks) else len(text)
            return text[pos:end]
    return None


def summary_mean(text, metric):
    """Parse a '  RMSE  Δ 평균 -0.0003 ...' aggregate line (no per-seed)."""
    m = re.search(r"^\s*%s\b[^\n]*?Δ\s*평균\s*([+-][0-9.]+)" % metric,
                  text, re.M)
    return float(m.group(1)) if m else None


def fmt_p(p):
    return f"{p:.1e}".replace("e", "×10^").replace("^-0", "^-").replace("^+0", "^")


# --------------------------------------------------------------------------- #
# self-test
# --------------------------------------------------------------------------- #
def self_test():
    fails = 0

    def check(name, cond):
        nonlocal fails
        print(("  ok   " if cond else "  FAIL ") + name)
        fails += 0 if cond else 1

    # exact_p against a hand value: deltas all -0.0024 -> t huge, p tiny
    _, t, p = exact_p([-0.0024] * 10)
    check("exact_p constant array: p ~ 0", p < 1e-6 and t < 0)
    m, _, _ = exact_p([-0.0031, -0.0027, -0.0032, -0.0027, -0.0022,
                       -0.0023, -0.0010, -0.0017, -0.0021, -0.0026])
    check("exact_p mean = -0.00236 (xsboot seen deltas)", abs(m - (-0.00236)) < 5e-6)
    # scipy agreement with a known two-sided t p
    _, _, p2 = exact_p([1, 2, 3, 4, 5])
    check("exact_p matches scipy ttest_1samp", abs(p2 - stats.ttest_1samp([1, 2, 3, 4, 5], 0).pvalue) < 1e-12)

    sample = (
        "===== blockA  (mode LDO) =====\n"
        "--- seed 0  (10 rows) ---\n"
        "  RMSE    naive 0.1 -> model 0.2   Δ +0.0005  95% CI [x]\n"
        "  drug_r  naive 0.3 -> model 0.2   Δ -0.0100  95% CI [x]\n"
        "--- seed 1  (10 rows) ---\n"
        "  RMSE    naive 0.1 -> model 0.2   Δ +0.0003  95% CI [x]\n"
        "  drug_r  naive 0.3 -> model 0.2   Δ -0.0152  95% CI [x]\n"
        "===== blockB  (mode LDO) =====\n"
        "--- seed 0  (10 rows) ---\n"
        "  RMSE    naive 0.1 -> model 0.2   Δ +9.9999  95% CI [x]\n"
    )
    bl = block(sample, "blockA")
    check("block() isolates the named block", bl is not None and "blockB" not in bl)
    sd = seed_deltas(bl, "drug_r")
    check("seed_deltas reads per-seed drug_r", sd == {0: -0.0100, 1: -0.0152})
    sd_r = seed_deltas(bl, "RMSE")
    check("seed_deltas reads per-seed RMSE", sd_r == {0: 0.0005, 1: 0.0003})
    check("block B RMSE not leaked into A", 9.9999 not in sd_r.values())
    summ = "  RMSE     Δ 평균 -0.0003  (seed 간 ...) p=0.278\n"
    check("summary_mean parses aggregate", summary_mean(summ, "RMSE") == -0.0003)

    print(f"\nself-test: {9 - fails}/9")
    return 1 if fails else 0


# --------------------------------------------------------------------------- #
# recomputation from raw logs
# --------------------------------------------------------------------------- #
EXPECT = {  # from 03_manuscript/prep/prof_fb_numbers.md
    "Table 2 LPO RMSE p": 1.3e-16,
    "Table 2 LCO RMSE p": 2.2e-7,
    "Table 5 LCO->GDSC1 seen drug_r p": 9.2e-8,
    "Table 5 scaffold LDO->GDSC1 seen drug_r p": 6.3e-7,
    "overlap-gain reduction %": 87.3,
    "S3 seed0-9 seen drug_r": 0.0042,
    "S3 seed0-9 seen RMSE": 0.0004,
    "S3 seed0-9 unseen drug_r": -0.0126,
    "S3 seed0-9 unseen RMSE": 0.0006,
}


def read(root, rel):
    p = root / rel
    if not p.exists():
        # fall back to basename, so the flat repo artifacts/ directory works
        p = root / Path(rel).name
    if not p.exists():
        return None
    return p.read_text(encoding="utf-8", errors="replace")


def recompute(root):
    results = {}
    missing = []

    def need(rel):
        t = read(root, rel)
        if t is None:
            missing.append(rel)
        return t

    # --- four exact p-values ---
    t = need("04_results/results/stepc_GDSC2_nz_LPO.md")
    if t:
        _, _, p = exact_p(list(seed_deltas(t, "RMSE").values()))
        results["Table 2 LPO RMSE p"] = p
    t = need("04_results/results/stepc_GDSC2_nz_LCO.md")
    if t:
        _, _, p = exact_p(list(seed_deltas(t, "RMSE").values()))
        results["Table 2 LCO RMSE p"] = p
    t = need("06_server/results/boot_vslocal_rerun9_20261211_part2.txt")
    if t:
        b = block(t, "xsboot_GDSC2_nz_LCO_GDSC1_seen_vslocal")
        if b:
            _, _, p = exact_p(list(seed_deltas(b, "drug_r").values()))
            results["Table 5 LCO->GDSC1 seen drug_r p"] = p
    t = need("06_server/results/boot_vslocal_full.txt")
    if t:
        b = block(t, "xsboot_GDSC2_nz_LDO_GDSC1_seen_vslocal")
        if b:
            _, _, p = exact_p(list(seed_deltas(b, "drug_r").values()))
            results["Table 5 scaffold LDO->GDSC1 seen drug_r p"] = p

    # --- 87% overlap-gain reduction ---
    tin = need("06_server/logs/xsboot.log")
    tout = need("06_server/logs/xsboot2.log")
    if tin and tout:
        # xsboot.log holds seen/unseen/all blocks sharing seed numbers; keep only
        # the first (seen) block so the per-seed dict is not overwritten.
        seen_in = tin.split("_unseen", 1)[0]
        din = seed_deltas(seen_in, "RMSE")
        mean_in = float(np.mean([din[s] for s in range(10) if s in din]))
        # xsboot2.log: first block is the seen comparison; take its RMSE summary
        mean_out = summary_mean(tout.split("_unseen", 1)[0], "RMSE")
        if mean_out is not None:
            results["overlap-gain reduction %"] = (
                (abs(mean_in) - abs(mean_out)) / abs(mean_in) * 100.0)

    # --- seed 0-9 subset of the scaffold-LDO (Table S3) column ---
    def subset_mean(rel, metric):
        t = need(rel)
        if not t:
            return None
        d = seed_deltas(t, metric)
        sub = [d[s] for s in range(10) if s in d]
        return float(np.mean(sub)) if len(sub) == 10 else None

    v = subset_mean("04_results/results/fin-05-boot-ldo-seen.log", "drug_r")
    if v is not None:
        results["S3 seed0-9 seen drug_r"] = v
    v = subset_mean("04_results/results/fin-05-boot-ldo-seen.log", "RMSE")
    if v is not None:
        results["S3 seed0-9 seen RMSE"] = v
    v = subset_mean("04_results/results/fin-06-boot-ldo-unseen.log", "drug_r")
    if v is not None:
        results["S3 seed0-9 unseen drug_r"] = v
    v = subset_mean("04_results/results/fin-06-boot-ldo-unseen.log", "RMSE")
    if v is not None:
        results["S3 seed0-9 unseen RMSE"] = v

    return results, missing


def match(key, got):
    exp = EXPECT[key]
    if "p" == key.split()[-1]:               # p-values: compare on the log scale
        return abs(np.log10(got) - np.log10(exp)) < 0.03
    if key.endswith("%"):
        return abs(got - exp) < 0.1
    return abs(got - exp) < 5e-5             # 4-decimal deltas


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--root", type=Path, default=DEFAULT_ROOT,
                    help="directory holding the raw bootstrap outputs (default: "
                         "this repo's artifacts/; also accepts a full DRP "
                         "workspace with 04_results/ and 06_server/)")
    a = ap.parse_args()
    if a.self_test:
        return self_test()

    results, missing = recompute(a.root)
    if missing:
        print("missing raw inputs under %s (recompute is partial):" % a.root)
        for m in missing:
            print("  -", m)
        print()
    fails = 0
    print(f"{'quantity':42s} {'recomputed':>14s}  {'published':>12s}  match")
    for key in EXPECT:
        if key not in results:
            print(f"{key:42s} {'(no input)':>14s}  {str(EXPECT[key]):>12s}  skip")
            continue
        got = results[key]
        ok = match(key, got)
        fails += 0 if ok else 1
        shown = fmt_p(got) if key.endswith("p") else f"{got:+.4f}" if "S3" in key else f"{got:.1f}"
        exp = fmt_p(EXPECT[key]) if key.endswith("p") else (
            f"{EXPECT[key]:+.4f}" if "S3" in key else f"{EXPECT[key]:.1f}")
        print(f"{key:42s} {shown:>14s}  {exp:>12s}  {'OK' if ok else 'MISMATCH'}")
    computed = [k for k in EXPECT if k in results]
    print(f"\n{len(computed) - fails}/{len(computed)} computed values match "
          f"03_manuscript/prep/prof_fb_numbers.md"
          + ("" if not missing else f"  ({len(missing)} inputs missing, skipped)"))
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
