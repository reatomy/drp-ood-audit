# Out-of-distribution limits of drug response prediction: a benchmarking and evaluation-protocol audit

Code for the manuscript *[title to be finalised]* (submitted to IEEE Access).
The repository reproduces every table in the paper from public data. It contains
no new predictive model claim: the paper reports where cell-line drug response
models fail to beat a mean-effects baseline, and how common evaluation choices
hide that failure.

> **Status:** pre-release (2026-12-11). Remaining before public release:
> copyright holder in `LICENSE`, `CITATION.cff`, Zenodo DOI.

## What is here

`scripts/` holds the full pipeline. Scripts are numbered in the order they were
written; the map below gives the order in which to run them for each result.

| Paper result | Scripts |
|---|---|
| Table 1 — tuned trees vs the mean-effects floor (LPO/LCO/LDO) | `02_baselines.sh` (DrEvalPy) → `04_summarize_baselines.py`; checked by `10_audit.py` |
| Table 2, Table 4 — residual model ("Step C") vs its own floor; interaction norm | `06_prepare_stepc_data.py` → `07_multiseed_stepc.sh` (runs `03_train_meanfx.py` per seed) → `08_paired_bootstrap.py` |
| Table 3 — four axes (gene count, capacity, PRISM merge, input defects) | `13_merge_prism.py`, `22_merge_check.py`, `23_subsample_drugs.py`, then `07` → `08` |
| Table 5, Table 6 — cross-study decomposition by drug membership | `17_stepc_crossstudy.py` → `08_paired_bootstrap.py` |
| Table 7 — tree ensembles in-study vs transferred | `15_crossstudy.sh` (DrEvalPy) → `16_crossstudy_report.py` |
| Table 8 — transferred models vs a target-study floor, with bootstrap CIs | `27_xs_localfloor_boot.py` (imports `16`) |
| Table 9 — Step C vs the target-study floor | `17_stepc_crossstudy.py --dump-pairs` → `26_boot_vslocal.sh` (runs `08`) → `28_boot_summary.py` |
| Discussion: conditional interaction term, ordering | `20_nonconformity.py`, `21_gate.py`, `24_trainpreds.py` |
| Discussion: calibrated intervals | `18_conformal.py` |
| Supplementary S1 — measurement-integrity audit | `10_audit.py`, `19_protocol_check.py`, `25_xs_agreement.py` |
| Environment and data | `00_setup_env.sh`, `00b_eval_env.sh`, `01_fetch_data.py`; gene-list repair `09_fix_gene_list.sh`, `11_fix_hparams_genelist.py`; report `05_report.sh` |

`19_protocol_check.py --self-test`, `27_xs_localfloor_boot.py --self-test` run
the pure-function checks without data.

## Environments

Two Python environments are used, because DrEvalPy does not install on the
Python version used for training.

| Environment | Python | Key packages (pinned in `requirements-*.txt`) |
|---|---|---|
| training (`03`, `06`–`08`, `13`, `17`–`28`) | 3.14 | torch 2.14.1 (CUDA 13.0), numpy 2.5.4, pandas 3.1.0, scipy 1.18.1, scikit-learn 1.9.1, lightgbm 4.7.0, xgboost 3.4.1, rdkit 2026.9.1 |
| evaluation (`02`, `15`, `16`) | 3.12 | drevalpy 1.7.0, pandas 2.3.3 |

Hardware used: one NVIDIA RTX PRO 5000 Blackwell (48 GB), bf16 autocast. GPU is
needed only for `03_train_meanfx.py`; everything that produces the paper's
statistics runs on CPU from saved predictions.

All scripts resolve paths from `DRP_ROOT` (default `~/drp`): data under
`$DRP_ROOT/data`, outputs under `$DRP_ROOT/results`.

## Data

No data are redistributed here. Sources:

- IMPROVE cross-study benchmark data, Zenodo record 15258451 (CCLE, CTRPv2,
  GDSC1, GDSC2, gCSI) — fetched by `01_fetch_data.py`.
- DrEvalPy data loaders (GDSC1/GDSC2/CTRPv2/CCLE response, landmark gene lists).
- PRISM Repurposing secondary screen (DepMap portal; manual download, terms of
  use apply) — merged by `13_merge_prism.py`.
- DrEvalPy response and feature data: Zenodo concept DOI 10.5281/zenodo.12633909,
  downloaded through DrEvalPy 1.7.0 loaders (November 2026).
- IMPROVE benchmark: Zenodo record 15258451 (published 2025-04-21).
- PRISM Repurposing secondary screen: `secondary-screen-dose-response-curve-parameters.csv`,
  `secondary-screen-replicate-collapsed-treatment-info.csv`,
  `secondary-screen-cell-line-info.csv`, sample annotation `repo-sample-annotation-20250818.txt`.

## Reproducing a table

```
export DRP_ROOT=/path/to/work
bash scripts/00_setup_env.sh && bash scripts/00b_eval_env.sh
python scripts/01_fetch_data.py
# then follow the row of the table above
```

Exact commands for every table are in `docs/REPRODUCE.md`; the full record of
executed jobs (script and arguments) is `docs/executed_jobs.tsv`.

## License and citation

Released under the MIT License (see `LICENSE`). `TODO` CITATION.cff and Zenodo DOI.
