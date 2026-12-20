# Directly Transferred Predictors Add Little Beyond a Target-Study Local Floor in Cancer Cell Line Drug Response Benchmarks

Code for the manuscript *Directly Transferred Predictors Add Little Beyond a
Target-Study Local Floor in Cancer Cell Line Drug Response Benchmarks*
(submitted to IEEE Access). The repository reproduces every table and figure in the paper from
public data. It contains no new predictive model claim: the paper reports where
cell-line drug response models fail to beat a mean-effects baseline, and how
common evaluation choices hide that failure.

> **Status:** released and archived at Zenodo. The all-versions concept DOI
> [10.5281/zenodo.25380711](https://doi.org/10.5281/zenodo.25380711) always
> resolves to the latest version. `v1.0.1` adds the equal-label nested
> calibration analysis (Table 6, Supplementary Table S12); `v1.0.0` is
> [10.5281/zenodo.25380712](https://doi.org/10.5281/zenodo.25380712). The
> manuscript has been submitted to IEEE Access.

## What is here

`scripts/` holds the full pipeline. Scripts are numbered in the order they were
written; the map below gives the order in which to run them for each result.

Table and figure numbers below follow the submitted manuscript. The old→new
numbering (the pre-revision draft used Tables 1–10) is recorded in
`03_manuscript/figures/figure_map.md` and the figure-reorganization guide; for
example old Table 5→new Table 3, old Table 8→new Table 4, old Table 9→new
Table 5, old Table 10→new Table 7, and old Tables 3/4/6/7→Supplementary Tables
S1/S2/S3/S4. Table 6 and Supplementary Table S12 (equal-label calibration) are
new in the submitted manuscript and have no pre-revision counterpart.

| Paper result | Scripts |
|---|---|
| Table 1 — tuned trees vs the mean-effects floor (LPO/LCO/LDO) | `02_baselines.sh` (DrEvalPy) → `04_summarize_baselines.py`; checked by `10_audit.py` |
| Table 2, Supplementary Table S2 — residual model ("Step C") vs its own floor; interaction norm and validation epoch | `06_prepare_stepc_data.py` → `07_multiseed_stepc.sh` (runs `03_train_meanfx.py` per seed) → `08_paired_bootstrap.py` |
| Supplementary Table S1 — four axes (gene count, capacity, PRISM merge, input defects) | `13_merge_prism.py`, `22_merge_check.py`, `23_subsample_drugs.py`, then `07` → `08` |
| Table 3, Supplementary Table S3 — cross-study decomposition by drug membership | `17_stepc_crossstudy.py` → `08_paired_bootstrap.py` |
| Supplementary Table S4 — tree ensembles in-study vs transferred | `15_crossstudy.sh` (DrEvalPy) → `16_crossstudy_report.py` |
| Table 4 — transferred models vs a target-study floor, with bootstrap CIs | `27_xs_localfloor_boot.py` (imports `16`) |
| Table 5, Supplementary Table S8 — residual network vs the target-study floor (summary and the 12-combination table) | `17_stepc_crossstudy.py --dump-pairs` → `26_boot_vslocal.sh` (runs `08`) → `28_boot_summary.py` |
| Supplementary Table S9 — conditional interaction term, disagreement ordering, gating | `20_nonconformity.py`, `21_gate.py`, `24_trainpreds.py` |
| Supplementary Table S10 — calibrated conformal intervals | `18_conformal.py` |
| Supplementary Table S11 — synthetic rank-8 positive control | `03_train_meanfx.py` (synthetic verification run) |
| Table 6, Supplementary Table S12 — equal-label nested calibration of transferred predictors against the local floor | `30_xs_calibrated_transfer.py` (reads the Table 4 run through `27`; fits nothing on a GPU) |
| Table 7, Supplementary Table S6 — measurement-integrity audit (defects and executable checks) | `10_audit.py`, `19_protocol_check.py`, `25_xs_agreement.py` |
| Supplementary Tables S5, S7 — data/version provenance and tuning configurations | documentation tables (see `docs/REPRODUCE.md`, `docs/executed_jobs.tsv`) |
| Exact p-values, the 87% overlap-gain reduction, and the seed 0–9 Table S3 column | `29_exact_pvalues.py` (recomputes from the raw bootstrap logs; `--self-test`) |
| Figures 1–3, Supplementary Figure S1 | `figures/make_figures.py` (redrawn from the shipped CSVs) |
| Environment and data | `00_setup_env.sh`, `00b_eval_env.sh`, `01_fetch_data.py`; gene-list repair `09_fix_gene_list.sh`, `11_fix_hparams_genelist.py`; report `05_report.sh` |

`19_protocol_check.py --self-test`, `27_xs_localfloor_boot.py --self-test`,
`29_exact_pvalues.py --self-test`, and `30_xs_calibrated_transfer.py --self-test`
run the pure-function checks without data. `30` reuses the mean-effects fit in
`03_train_meanfx.py`, so it needs PyTorch installed (a CPU build is enough).

`artifacts/` ships every summary, report and bootstrap log the tables and
figures are read from (~10 MB; see `artifacts/MANIFEST` and
`docs/ARCHIVE_CANDIDATES.md`), each at a path mirroring its source
(`artifacts/04_results/results/…`, `artifacts/06_server/…`), so the CPU-only
checks in `docs/REPRODUCE.md` run from a clean clone with no server data.

## Environments

Two Python environments are used, because DrEvalPy does not install on the
Python version used for training.

| Environment | Python | Key packages (pinned in `requirements-*.txt`) |
|---|---|---|
| training (`03`, `06`–`08`, `13`, `17`–`28`, `30`) | 3.14 | torch 2.14.1 (CUDA 13.0), numpy 2.5.4, pandas 3.1.0, scipy 1.18.1, scikit-learn 1.9.1, lightgbm 4.7.0, xgboost 3.4.1, rdkit 2026.9.1 |
| evaluation (`02`, `15`, `16`) | 3.12 | drevalpy 1.7.0, pandas 2.3.3 |

Hardware used: one NVIDIA RTX PRO 5000 Blackwell (48 GB), bf16 autocast. GPU is
needed only for `03_train_meanfx.py`; everything that produces the paper's
statistics runs on CPU from saved predictions.

All scripts resolve paths from `DRP_ROOT` (default `~/drp`): data under
`$DRP_ROOT/data`, outputs under `$DRP_ROOT/results`.

## Data

No data are redistributed here. Sources:

- DrEvalPy data loaders (GDSC1/GDSC2/CTRPv2/CCLE response, landmark gene lists).
- PRISM Repurposing secondary screen (DepMap portal; manual download, terms of
  use apply) — merged by `13_merge_prism.py`.
- DrEvalPy response and feature data: Zenodo concept DOI 10.5281/zenodo.12633909,
  downloaded through DrEvalPy 1.7.0 loaders (November 2026).
- PRISM Repurposing secondary screen: `secondary-screen-dose-response-curve-parameters.csv`,
  `secondary-screen-replicate-collapsed-treatment-info.csv`,
  `secondary-screen-cell-line-info.csv`, sample annotation `repo-sample-annotation-20250818.txt`.

`01_fetch_data.py` also downloads the IMPROVE cross-study benchmark archive
(Zenodo record 15258451), but no analysis in the paper reads it; it is not a
data source for any reported result. Pass `--skip-zenodo` to skip it.

## Reproducing a table

```
export DRP_ROOT=/path/to/work
bash scripts/00_setup_env.sh && bash scripts/00b_eval_env.sh
python scripts/01_fetch_data.py
# then follow the row of the table above
```

Exact commands for every table are in `docs/REPRODUCE.md`; the full record of
executed jobs (script and arguments) is `docs/executed_jobs.tsv`.

The three main figures and the supplementary figure are redrawn from the CSVs
shipped in `figures/` (no server data needed):

```
python figures/make_figures.py        # needs matplotlib, pandas (numpy)
```

## License and citation

Released under the MIT License (see `LICENSE`). `CITATION.cff` carries the
author list; its `version`, `date-released` and `doi` are filled when the
Zenodo archive is created at release.
