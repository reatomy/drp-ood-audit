# Data-archive candidates (Zenodo)

**Status: all 128 files below are now included in this repository under
`artifacts/` (see `artifacts/MANIFEST`); nothing here is uploaded to an
external archive.** This document records which result files the paper's
tables and figures are read from. The set is small enough (~9.7 MB) to ship
with the code, so it is kept in-repo rather than in a separate data archive; a
Zenodo record paired with the code DOI remains an option if a larger data
release (e.g. the saved predictions) is wanted later. The author decides
whether and when to upload anything beyond this.

## Scope

The analysis server holds the complete result tree
(`06_server/results/`, **~5.9 GB**). Almost all of that is per-seed
prediction CSVs and intermediate dumps produced by the DrEvalPy runs
(`base_*`, `xs_*`) and the bootstrap jobs (`xsboot_*`, `stepc_*`,
`gate_*`), plus runs superseded during the project. Those are **not**
needed to read any number in the paper and are **excluded** from the
repository and from this candidate list; they would only be needed to
re-run a bootstrap from saved predictions rather than from the recorded
summaries.

The files below are the curated summaries, reports and raw bootstrap
logs that the tables and figures are **transcribed directly from**. All of
them are shipped in the repo under `artifacts/`, each at a path that mirrors
its source location (`artifacts/04_results/results/…`,
`artifacts/06_server/results/…`, `artifacts/06_server/logs/…`); the CPU-only
reproducibility checks read their inputs from there (see `docs/REPRODUCE.md`).

**Total: 128 files, 9,734,306 bytes (~9.7 MB).** v1.0.1 adds 19 files
(206,574 bytes) for Table 6 and Supplementary Table S12 — the equal-label
calibration outputs and the five Table 4 summaries they read; the running total
is the footer of `artifacts/MANIFEST`. Paths below are relative to
the DRP workspace root and are reproduced one-for-one under `artifacts/`.

Exact job-to-file correspondence for each row is in `docs/REPRODUCE.md`
and `docs/executed_jobs.tsv`.

## By paper element

### Table 1 — tuned trees vs the mean-effects floor
_4 files, 25,550 bytes (~0.03 MB)_

| file | bytes |
|---|---:|
| `04_results/results/baseline_GDSC2.csv` | 6,175 |
| `04_results/results/baseline_GDSC2.md` | 4,955 |
| `04_results/results/baseline_TOYv1.csv` | 8,571 |
| `04_results/results/baseline_TOYv1.md` | 5,849 |

### Table 2, Supp. Table S2 — residual model vs its own floor
_4 files, 21,557 bytes (~0.02 MB)_

| file | bytes |
|---|---:|
| `04_results/results/stepc_GDSC2_nz_LCO.md` | 4,074 |
| `04_results/results/stepc_GDSC2_nz_LDO.md` | 4,066 |
| `04_results/results/stepc_GDSC2_nz_LDO_scaffold.md` | 9,239 |
| `04_results/results/stepc_GDSC2_nz_LPO.md` | 4,178 |

### Supp. Table S1 — gene count, capacity, PRISM merge, input defects
_13 files, 74,458 bytes (~0.07 MB)_

| file | bytes |
|---|---:|
| `04_results/results/mergecheck_GDSC2_PRISM_LDO.md` | 1,747 |
| `04_results/results/mergecheck_GDSC2_PRISM_b247_LDO.md` | 1,675 |
| `04_results/results/mergecheck_GDSC2_PRISM_b500_LDO.md` | 1,755 |
| `04_results/results/stepc_CTRPv2_LPO.md` | 4,173 |
| `04_results/results/stepc_GDSC1_nz_LPO.md` | 4,178 |
| `04_results/results/stepc_GDSC2_PRISM_LDO.md` | 9,664 |
| `04_results/results/stepc_GDSC2_PRISM_LDO_cap.md` | 4,316 |
| `04_results/results/stepc_GDSC2_PRISM_LDO_lr2e4.md` | 4,328 |
| `04_results/results/stepc_GDSC2_PRISM_LPO.md` | 9,844 |
| `04_results/results/stepc_GDSC2_PRISM_b247_LDO.md` | 9,707 |
| `04_results/results/stepc_GDSC2_PRISM_b500_LDO.md` | 9,736 |
| `04_results/results/stepc_GDSC2_morgan_LDO.md` | 4,006 |
| `04_results/results/stepc_GDSC2_nz_morgan_LDO_scaffold.md` | 9,329 |

### Table 3, Supp. Table S3 — cross-study decomposition by drug membership
_20 files, 85,659 bytes (~0.09 MB)_

| file | bytes |
|---|---:|
| `04_results/results/crossstudy_CTRPv2_LPO.md` | 5,331 |
| `04_results/results/crossstudy_GDSC1_LPO.md` | 3,013 |
| `04_results/results/crossstudy_GDSC2_LPO.md` | 3,007 |
| `04_results/results/crossstudy_stepc_CTRPv2_LPO.md` | 1,952 |
| `04_results/results/crossstudy_stepc_GDSC1_nz_LPO.md` | 1,971 |
| `04_results/results/crossstudy_stepc_GDSC2_LPO.md` | 1,965 |
| `04_results/results/crossstudy_stepc_GDSC2_nz_LCO.md` | 1,975 |
| `04_results/results/crossstudy_stepc_GDSC2_nz_LDO.md` | 1,975 |
| `04_results/results/crossstudy_stepc_GDSC2_nz_LPO.md` | 1,971 |
| `04_results/results/fin-01-xs-lco.log` | 3,101 |
| `04_results/results/fin-02-boot-lco-seen.log` | 3,642 |
| `04_results/results/fin-03-boot-lco-unseen.log` | 3,731 |
| `04_results/results/fin-04-xs-ldo.log` | 3,217 |
| `04_results/results/fin-05-boot-ldo-seen.log` | 8,889 |
| `04_results/results/fin-06-boot-ldo-unseen.log` | 8,962 |
| `04_results/results/local_floor_crossstudy.md` | 3,368 |
| `04_results/results/row_matched_comparison.md` | 3,313 |
| `06_server/logs/xsboot.log` | 10,951 |
| `06_server/logs/xsboot2.log` | 2,746 |
| `06_server/results/boot_xs_nz_fwd_LPO_20261211.txt` | 10,579 |

### Supp. Table S4 — tree ensembles in-study vs transferred
_7 files, 1,945,190 bytes (~1.95 MB)_

| file | bytes |
|---|---:|
| `04_results/results/fin-07-trees-reverse.log` | 636,258 |
| `04_results/results/fin-08-trees-report.log` | 3,064 |
| `04_results/results/xs-01-ctrpv2-lpo.log` | 1,280 |
| `04_results/results/xs-02-ctrpv2-lpo.log` | 659,499 |
| `04_results/results/xs-03-report.log` | 5,375 |
| `04_results/results/xs-04-gdsc2-gdsc1-lpo.log` | 636,663 |
| `04_results/results/xs-05-report.log` | 3,051 |

### Table 4 — transferred models vs a target-study floor (bootstrap CIs)
_1 files, 7,260 bytes (~0.01 MB)_

| file | bytes |
|---|---:|
| `06_server/results/xs_localfloor_boot_20261211.txt` | 7,260 |

### Table 5, Supp. Table S8 — residual network vs target-study floor
_6 files, 65,662 bytes (~0.07 MB)_

| file | bytes |
|---|---:|
| `04_results/results/boot-01-ldo-vslocal.log` | 11,051 |
| `04_results/results/stepc_boot_vslocal.md` | 5,213 |
| `04_results/results/stepc_local_floor.md` | 6,258 |
| `06_server/results/boot_vslocal_full.txt` | 10,756 |
| `06_server/results/boot_vslocal_rerun9_20261211.txt` | 17,905 |
| `06_server/results/boot_vslocal_rerun9_20261211_part2.txt` | 14,479 |

### Supp. Table S9 — conditional interaction term, gating
_21 files, 344,216 bytes (~0.34 MB)_

| file | bytes |
|---|---:|
| `04_results/results/breadth-01-stepc-b500.log` | 61,018 |
| `04_results/results/breadth-02-stepc-b247.log` | 60,993 |
| `04_results/results/breadth-03-gate-b500.log` | 2,176 |
| `04_results/results/breadth-04-gate-b247.log` | 2,443 |
| `04_results/results/gate-01-nz-30seed.log` | 44,823 |
| `04_results/results/gate-02-nz-gate.log` | 1,553 |
| `04_results/results/gate-03-nz-boot-ungated.log` | 8,844 |
| `04_results/results/gate-04-nz-boot-floor.log` | 8,790 |
| `04_results/results/gate-05-prism-lpo.log` | 59,952 |
| `04_results/results/gate-06-prism-lpo-gate.log` | 1,580 |
| `04_results/results/gate-07-prism-boot-ungated.log` | 9,201 |
| `04_results/results/gate-08-prism-boot-floor.log` | 9,114 |
| `04_results/results/gate_GDSC2_PRISM_LDO.md` | 1,330 |
| `04_results/results/gate_GDSC2_PRISM_LPO.md` | 1,332 |
| `04_results/results/gate_GDSC2_nz_LDO.md` | 1,315 |
| `04_results/results/gate_GDSC2_nz_morgan_LDO.md` | 1,350 |
| `04_results/results/gate_bootstrap_GDSC2_PRISM_LDO.md` | 1,815 |
| `04_results/results/gate_control_GDSC2_PRISM_LDO.md` | 2,312 |
| `04_results/results/repr-01-prep-morgan.log` | 1,502 |
| `04_results/results/repr-02-stepc.log` | 61,167 |
| `04_results/results/repr-03-gate.log` | 1,606 |

### Supp. Table S10 — calibrated conformal intervals
_2 files, 7,460 bytes (~0.01 MB)_

| file | bytes |
|---|---:|
| `04_results/results/conformal_GDSC2_PRISM_LDO.md` | 3,640 |
| `04_results/results/conformal_GDSC2_nz_LDO.md` | 3,820 |

### Table 6, Supp. Table S6 — measurement-integrity audit
_10 files, 46,656 bytes (~0.05 MB)_

| file | bytes |
|---|---:|
| `04_results/results/agr-01-pairs-rev.log` | 3,410 |
| `04_results/results/agr-02-agreement-rev.log` | 430 |
| `04_results/results/gdsc2-09-audit.log` | 5,134 |
| `04_results/results/gdsc2-14-audit.log` | 6,384 |
| `04_results/results/gdsc2-16-audit.log` | 6,692 |
| `04_results/results/gdsc2-20-audit.log` | 7,200 |
| `04_results/results/nz-02-audit.log` | 3,740 |
| `04_results/results/prism-04-audit.log` | 7,878 |
| `04_results/results/rev-02-audit.log` | 3,718 |
| `04_results/results/xs_agreement.md` | 2,070 |

### Supp. Tables S5, S7 — pipeline run logs (data/version & tuning provenance)
_36 files, 7,096,536 bytes (~7.10 MB)_

| file | bytes |
|---|---:|
| `04_results/results/gdsc2-01-prep.log` | 1,351 |
| `04_results/results/gdsc2-02-stepc-ldo.log` | 21,165 |
| `04_results/results/gdsc2-03-baseline-ldo-fixed.log` | 548,998 |
| `04_results/results/gdsc2-06-stepc-lpo.log` | 20,585 |
| `04_results/results/gdsc2-07-stepc-lco.log` | 20,296 |
| `04_results/results/gdsc2-08-report.log` | 5,519 |
| `04_results/results/gdsc2-10-base-ldo.log` | 617,661 |
| `04_results/results/gdsc2-11-base-lpo.log` | 619,271 |
| `04_results/results/gdsc2-12-base-lco.log` | 618,715 |
| `04_results/results/gdsc2-13-report.log` | 5,164 |
| `04_results/results/gdsc2-15-base-ldo-genes.log` | 623,306 |
| `04_results/results/gdsc2-17-base-lpo.log` | 624,057 |
| `04_results/results/gdsc2-18-base-lco.log` | 623,935 |
| `04_results/results/gdsc2-19-report.log` | 5,164 |
| `04_results/results/gdsc2-lco.log` | 829,579 |
| `04_results/results/gdsc2-ldo.log` | 828,523 |
| `04_results/results/gdsc2-lpo.log` | 830,046 |
| `04_results/results/gdsc2-report.log` | 6,001 |
| `04_results/results/nz-01-prep.log` | 1,491 |
| `04_results/results/nz-03-stepc-lco.log` | 20,697 |
| `04_results/results/nz-03-stepc-ldo.log` | 20,980 |
| `04_results/results/nz-03-stepc-lpo.log` | 20,863 |
| `04_results/results/nz-04-crossstudy.log` | 410 |
| `04_results/results/prism-01-prep-gdsc2-morgan.log` | 1,380 |
| `04_results/results/prism-02-stepc-gdsc2-morgan.log` | 21,132 |
| `04_results/results/prism-03-stepc-merged.log` | 21,307 |
| `04_results/results/prism-05-stepc-merged-lr.log` | 22,075 |
| `04_results/results/prism-06-stepc-merged-cap.log` | 22,102 |
| `04_results/results/prism-07-stepc-merged-30seed.log` | 44,252 |
| `04_results/results/rev-01-prep-gdsc1.log` | 1,498 |
| `04_results/results/rev-03-stepc-lpo.log` | 20,834 |
| `04_results/results/rev-04-crossstudy.log` | 3,100 |
| `04_results/results/rev-05-boot-seen.log` | 3,746 |
| `04_results/results/rev-06-boot-unseen.log` | 3,718 |
| `04_results/results/rev-07-boot-morgan-ungated.log` | 8,800 |
| `04_results/results/rev-08-boot-morgan-control.log` | 8,815 |

### Control / superseded summaries kept for provenance
_4 files, 14,102 bytes (~0.01 MB)_

| file | bytes |
|---|---:|
| `04_results/results/stepc_GDSC2_LCO.md` | 3,759 |
| `04_results/results/stepc_GDSC2_LDO.md` | 3,944 |
| `04_results/results/stepc_GDSC2_LPO.md` | 3,989 |
| `04_results/results/stepc_TOYv1_LDO.md` | 2,410 |

## Added 2026-12-16

Two read-only collections taken from the analysis server when the manuscript's
remaining data placeholders were filled. They are the sources for Supplementary
Table S5 (dataset release files, software versions, gene-list sizes),
Supplementary Table S7 (per-fold selected hyperparameters) and Supplementary
Note S1.3 (local-floor fold assignment and per-fold support).

- `artifacts/06_server/results/manuscript_data_items_20261216.md`
- `artifacts/06_server/results/localfloor_perfold_support_20261216.md`
