# Server-only facts for the manuscript DATA markers

Collected 2026-12-16T16:12:23+09:00 on the analysis server (read-only).

## 1. Per-fold selected hyperparameters (Supplementary Table S7)

### LPO  (`results/base_20261123_2240`)

**MultiViewXGBoost** (7 folds)

| fold | colsample_bytree | drug_views | learning_rate | max_depth | reg_alpha | reg_lambda | subsample |
|---|---|---|---|---|---|---|---|
| 0 | 0.8 | fingerprints | 0.1 | 10 | 1 | 0.1 | 0.8 |
| 1 | 0.8 | fingerprints | 0.1 | 10 | 1 | 0.1 | 0.8 |
| 2 | 0.6 | fingerprints | 0.1 | 10 | 1 | 0.1 | 0.8 |
| 3 | 0.8 | fingerprints | 0.1 | 10 | 1 | 0.1 | 0.8 |
| 4 | 0.8 | fingerprints | 0.1 | 10 | 1 | 0.1 | 0.8 |
| 5 | 0.8 | fingerprints | 0.1 | 10 | 1 | 0.1 | 0.8 |
| 6 | 0.6 | fingerprints | 0.1 | 10 | 1 | 0.1 | 0.8 |

view_configs across folds: 2 distinct
    {"cell_line_views": ["gene_expression", "mutations"], "gene_lists": {"gene_expression": "landmark_genes_reduced", "mutations": "drug_target_genes_all_drugs"}}
    {"cell_line_views": ["gene_expression"], "gene_lists": {"gene_expression": "landmark_genes_reduced"}}

**MultiViewLightGBM** (7 folds)

| fold | colsample_bytree | drug_views | learning_rate | num_leaves | reg_alpha | reg_lambda | subsample |
|---|---|---|---|---|---|---|---|
| 0 | 0.8 | fingerprints | 0.1 | 63 | 0 | 1 | 0.8 |
| 1 | 0.8 | fingerprints | 0.1 | 63 | 0 | 0 | 0.8 |
| 2 | 0.8 | fingerprints | 0.1 | 127 | 0 | 0 | 0.8 |
| 3 | 0.6 | fingerprints | 0.1 | 127 | 0 | 0.1 | 0.8 |
| 4 | 0.8 | fingerprints | 0.1 | 127 | 0 | 1 | 0.8 |
| 5 | 0.8 | fingerprints | 0.1 | 127 | 0 | 1 | 0.8 |
| 6 | 0.8 | fingerprints | 0.1 | 127 | 0 | 0.1 | 0.8 |

view_configs across folds: 2 distinct
    {"cell_line_views": ["gene_expression", "mutations"], "gene_lists": {"gene_expression": "landmark_genes_reduced", "mutations": "drug_target_genes_all_drugs"}}
    {"cell_line_views": ["gene_expression"], "gene_lists": {"gene_expression": "landmark_genes_reduced"}}

**GradientBoosting** (7 folds)

| fold | cell_line_views | drug_views | gene_list | learning_rate | max_depth | max_iter |
|---|---|---|---|---|---|---|
| 0 | gene_expression | fingerprints | landmark_genes_reduced | 0.1 | 30 | 100 |
| 1 | gene_expression | fingerprints | landmark_genes_reduced | 0.1 | 10 | 100 |
| 2 | gene_expression | fingerprints | landmark_genes_reduced | 0.1 | 30 | 100 |
| 3 | gene_expression | fingerprints | landmark_genes_reduced | 0.1 | 30 | 100 |
| 4 | gene_expression | fingerprints | landmark_genes_reduced | 0.1 | 30 | 100 |
| 5 | gene_expression | fingerprints | landmark_genes_reduced | 0.1 | 10 | 100 |
| 6 | gene_expression | fingerprints | landmark_genes_reduced | 0.1 | 10 | 100 |

view_configs across folds: 1 distinct
    {}

**RandomForest** (7 folds)

| fold | cell_line_views | criterion | drug_views | gene_list | max_depth | max_samples | n_estimators | n_jobs |
|---|---|---|---|---|---|---|---|---|
| 0 | gene_expression | squared_error | fingerprints | landmark_genes_reduced | 30 | 0.2 | 100 | -1 |
| 1 | gene_expression | squared_error | fingerprints | landmark_genes_reduced | 30 | 0.2 | 100 | -1 |
| 2 | gene_expression | squared_error | fingerprints | landmark_genes_reduced | 30 | 0.2 | 100 | -1 |
| 3 | gene_expression | squared_error | fingerprints | landmark_genes_reduced | 30 | 0.2 | 100 | -1 |
| 4 | gene_expression | squared_error | fingerprints | landmark_genes_reduced | 30 | 0.2 | 100 | -1 |
| 5 | gene_expression | squared_error | fingerprints | landmark_genes_reduced | 30 | 0.2 | 100 | -1 |
| 6 | gene_expression | squared_error | fingerprints | landmark_genes_reduced | 30 | 0.2 | 100 | -1 |

view_configs across folds: 1 distinct
    {}

### LCO  (`results/base_20261124_0526`)

**MultiViewXGBoost** (7 folds)

| fold | colsample_bytree | drug_views | learning_rate | max_depth | reg_alpha | reg_lambda | subsample |
|---|---|---|---|---|---|---|---|
| 0 | 0.6 | fingerprints | 0.1 | 10 | 1 | 0.1 | 0.8 |
| 1 | 0.6 | fingerprints | 0.1 | 10 | 0 | 0.1 | 0.8 |
| 2 | 0.6 | fingerprints | 0.1 | 10 | 1 | 0.1 | 0.8 |
| 3 | 0.8 | fingerprints | 0.1 | 10 | 1 | 0.1 | 0.8 |
| 4 | 0.6 | fingerprints | 0.1 | 10 | 1 | 0.1 | 0.8 |
| 5 | 0.8 | fingerprints | 0.1 | 10 | 1 | 0.1 | 0.8 |
| 6 | 0.6 | fingerprints | 0.1 | 10 | 1 | 0.1 | 0.8 |

view_configs across folds: 2 distinct
    {"cell_line_views": ["gene_expression", "mutations"], "gene_lists": {"gene_expression": "landmark_genes_reduced", "mutations": "drug_target_genes_all_drugs"}}
    {"cell_line_views": ["gene_expression"], "gene_lists": {"gene_expression": "landmark_genes_reduced"}}

**MultiViewLightGBM** (7 folds)

| fold | colsample_bytree | drug_views | learning_rate | num_leaves | reg_alpha | reg_lambda | subsample |
|---|---|---|---|---|---|---|---|
| 0 | 0.6 | fingerprints | 0.1 | 127 | 0 | 0.1 | 0.8 |
| 1 | 0.8 | fingerprints | 0.1 | 127 | 0 | 1 | 0.8 |
| 2 | 0.8 | fingerprints | 0.1 | 63 | 0 | 0.1 | 0.8 |
| 3 | 0.8 | fingerprints | 0.1 | 127 | 1 | 0.1 | 0.8 |
| 4 | 0.6 | fingerprints | 0.1 | 127 | 0 | 0 | 0.8 |
| 5 | 0.8 | fingerprints | 0.1 | 63 | 0 | 1 | 0.8 |
| 6 | 0.8 | fingerprints | 0.1 | 127 | 0 | 1 | 0.8 |

view_configs across folds: 2 distinct
    {"cell_line_views": ["gene_expression", "mutations"], "gene_lists": {"gene_expression": "landmark_genes_reduced", "mutations": "drug_target_genes_all_drugs"}}
    {"cell_line_views": ["gene_expression"], "gene_lists": {"gene_expression": "landmark_genes_reduced"}}

**GradientBoosting** (7 folds)

| fold | cell_line_views | drug_views | gene_list | learning_rate | max_depth | max_iter |
|---|---|---|---|---|---|---|
| 0 | gene_expression | fingerprints | landmark_genes_reduced | 0.1 | 30 | 100 |
| 1 | gene_expression | fingerprints | landmark_genes_reduced | 0.1 | 10 | 100 |
| 2 | gene_expression | fingerprints | landmark_genes_reduced | 0.1 | 30 | 100 |
| 3 | gene_expression | fingerprints | landmark_genes_reduced | 0.1 | 30 | 100 |
| 4 | gene_expression | fingerprints | landmark_genes_reduced | 0.1 | 10 | 100 |
| 5 | gene_expression | fingerprints | landmark_genes_reduced | 0.1 | 10 | 100 |
| 6 | gene_expression | fingerprints | landmark_genes_reduced | 0.1 | 30 | 100 |

view_configs across folds: 1 distinct
    {}

**RandomForest** (7 folds)

| fold | cell_line_views | criterion | drug_views | gene_list | max_depth | max_samples | n_estimators | n_jobs |
|---|---|---|---|---|---|---|---|---|
| 0 | gene_expression | squared_error | fingerprints | landmark_genes_reduced | 30 | 0.2 | 100 | -1 |
| 1 | gene_expression | squared_error | fingerprints | landmark_genes_reduced | 30 | 0.2 | 100 | -1 |
| 2 | gene_expression | squared_error | fingerprints | landmark_genes_reduced | 30 | 0.2 | 100 | -1 |
| 3 | gene_expression | squared_error | fingerprints | landmark_genes_reduced | 30 | 0.2 | 100 | -1 |
| 4 | gene_expression | squared_error | fingerprints | landmark_genes_reduced | 30 | 0.2 | 100 | -1 |
| 5 | gene_expression | squared_error | fingerprints | landmark_genes_reduced | 30 | 0.2 | 100 | -1 |
| 6 | gene_expression | squared_error | fingerprints | landmark_genes_reduced | 30 | 0.2 | 100 | -1 |

view_configs across folds: 1 distinct
    {}

### LDO  (`results/base_20261123_1555`)

**MultiViewXGBoost** (7 folds)

| fold | colsample_bytree | drug_views | learning_rate | max_depth | reg_alpha | reg_lambda | subsample |
|---|---|---|---|---|---|---|---|
| 0 | 0.6 | fingerprints | 0.1 | 10 | 1 | 0.1 | 0.8 |
| 1 | 0.6 | fingerprints | 0.1 | 10 | 1 | 0.1 | 0.8 |
| 2 | 0.6 | fingerprints | 0.1 | 10 | 1 | 0.1 | 0.8 |
| 3 | 0.6 | fingerprints | 0.1 | 10 | 0 | 0.1 | 0.8 |
| 4 | 0.8 | fingerprints | 0.1 | 10 | 0 | 0.1 | 0.8 |
| 5 | 0.8 | fingerprints | 0.1 | 10 | 1 | 0.1 | 0.8 |
| 6 | 0.8 | fingerprints | 0.1 | 10 | 1 | 0.1 | 0.8 |

view_configs across folds: 2 distinct
    {"cell_line_views": ["gene_expression", "mutations"], "gene_lists": {"gene_expression": "landmark_genes_reduced", "mutations": "drug_target_genes_all_drugs"}}
    {"cell_line_views": ["gene_expression"], "gene_lists": {"gene_expression": "landmark_genes_reduced"}}

**MultiViewLightGBM** (7 folds)

| fold | colsample_bytree | drug_views | learning_rate | num_leaves | reg_alpha | reg_lambda | subsample |
|---|---|---|---|---|---|---|---|
| 0 | 0.6 | fingerprints | 0.1 | 127 | 1 | 1 | 0.8 |
| 1 | 0.6 | fingerprints | 0.1 | 31 | 0 | 1 | 0.8 |
| 2 | 0.6 | fingerprints | 0.1 | 31 | 0 | 0 | 0.8 |
| 3 | 0.6 | fingerprints | 0.1 | 63 | 1 | 1 | 0.8 |
| 4 | 0.8 | fingerprints | 0.1 | 31 | 1 | 0.1 | 0.8 |
| 5 | 0.6 | fingerprints | 0.1 | 63 | 0 | 0.1 | 0.8 |
| 6 | 0.8 | fingerprints | 0.1 | 31 | 0 | 1 | 0.8 |

view_configs across folds: 2 distinct
    {"cell_line_views": ["gene_expression", "mutations"], "gene_lists": {"gene_expression": "landmark_genes_reduced", "mutations": "drug_target_genes_all_drugs"}}
    {"cell_line_views": ["gene_expression"], "gene_lists": {"gene_expression": "landmark_genes_reduced"}}

**GradientBoosting** (7 folds)

| fold | cell_line_views | drug_views | gene_list | learning_rate | max_depth | max_iter |
|---|---|---|---|---|---|---|
| 0 | gene_expression | fingerprints | landmark_genes_reduced | 0.1 | 30 | 100 |
| 1 | gene_expression | fingerprints | landmark_genes_reduced | 0.01 | 10 | 100 |
| 2 | gene_expression | fingerprints | landmark_genes_reduced | 0.1 | 5 | 100 |
| 3 | gene_expression | fingerprints | landmark_genes_reduced | 0.01 | 5 | 100 |
| 4 | gene_expression | fingerprints | landmark_genes_reduced | 0.1 | 10 | 100 |
| 5 | gene_expression | fingerprints | landmark_genes_reduced | 0.01 | 5 | 100 |
| 6 | gene_expression | fingerprints | landmark_genes_reduced | 0.01 | 5 | 100 |

view_configs across folds: 1 distinct
    {}

**RandomForest** (7 folds)

| fold | cell_line_views | criterion | drug_views | gene_list | max_depth | max_samples | n_estimators | n_jobs |
|---|---|---|---|---|---|---|---|---|
| 0 | gene_expression | squared_error | fingerprints | landmark_genes_reduced | 5 | 0.2 | 100 | -1 |
| 1 | gene_expression | squared_error | fingerprints | landmark_genes_reduced | 10 | 0.2 | 100 | -1 |
| 2 | gene_expression | squared_error | fingerprints | landmark_genes_reduced | 30 | 0.2 | 100 | -1 |
| 3 | gene_expression | squared_error | fingerprints | landmark_genes_reduced | 5 | 0.2 | 100 | -1 |
| 4 | gene_expression | squared_error | fingerprints | landmark_genes_reduced | 5 | 0.2 | 100 | -1 |
| 5 | gene_expression | squared_error | fingerprints | landmark_genes_reduced | 30 | 0.2 | 100 | -1 |
| 6 | gene_expression | squared_error | fingerprints | landmark_genes_reduced | 30 | 0.2 | 100 | -1 |

view_configs across folds: 1 distinct
    {}

## 2. Dataset release files (Methods II-A, Supplementary Table S5)

### VERSIONS.txt
```
improve_zenodo_record=15258451 version=? published=2025-04-21
```

### drevalpy distribution (data/drevalpy)
```
CCLE
CTRPv1
CTRPv2
CTRPv2_sample_test
GDSC1
GDSC2
meta
meta.bak_20261116_1533
TOYv1
```

### Response and feature files per screen
**GDSC1**: DIPK_features, GDSC1.csv, cell_line_names.csv, copy_number_variation_gistic.csv, drug_chemberta_embeddings.csv, drug_fingerprints, drug_graphs, drug_names.csv, drug_smiles.csv, drug_smilesvec.csv, gene_expression.csv, methylation.csv, mutations.csv, pathway_features.csv, proteomics.csv
**GDSC2**: DIPK_features, GDSC2.csv, cell_line_names.csv, copy_number_variation_gistic.csv, drug_chemberta_embeddings.csv, drug_fingerprints, drug_graphs, drug_names.csv, drug_smiles.csv, drug_smilesvec.csv, gene_expression.csv, methylation.csv, mutations.csv, pathway_features.csv, proteomics.csv
**CTRPv2**: CTRPv2.csv, DIPK_features, cell_line_names.csv, copy_number_variation_gistic.csv, drug_chemberta_embeddings.csv, drug_fingerprints, drug_graphs, drug_names.csv, drug_smiles.csv, drug_smilesvec.csv, gene_expression.csv, methylation.csv, mutations.csv, pathway_features.csv, proteomics.csv
**CCLE**: CCLE.csv, DIPK_features, cell_line_names.csv, copy_number_variation_gistic.csv, drug_chemberta_embeddings.csv, drug_fingerprints, drug_graphs, drug_names.csv, drug_smiles.csv, drug_smilesvec.csv, gene_expression.csv, methylation.csv, mutations.csv, pathway_features.csv, proteomics.csv

### Gene lists (line counts include the header)
```
14 $DRP_ROOT/data/drevalpy/meta/gene_lists/landmark_genes.csv
  14 $DRP_ROOT/data/drevalpy/meta/gene_lists/landmark_genes.toy_original.csv
 279 $DRP_ROOT/data/drevalpy/meta/gene_lists/landmark_genes_proteomics.csv
 271 $DRP_ROOT/data/drevalpy/meta/gene_lists/landmark_genes_reduced.csv
 578 total
```

### IMPROVE archive
```
$DRP_ROOT/data/improve:
total 281800
-rw-rw-r-- 1 user user 288561534 Nov 11 13:38 csa_data.zip

$DRP_ROOT/data/improve_extract:
total 55156
-rw-r--r-- 1 user user   339505 Oct 14  2023 drug_info.tsv
-rw-r--r-- 1 user user 56137208 Oct 14  2023 response.tsv
```

### Processed dataset manifests
- **GDSC2**: `{"add_omics": [], "cell_dim": 270, "dataset": "GDSC2", "drug_dim": 768, "drug_features": "chemberta", "gene_list": "landmark_genes_reduced", "label": "AUC_curvecurator", "n_cells": 1010, "n_drugs": 287, "n_pairs": 229229, "smiles_coverage": "246/287", "standardized": true}`
- **GDSC2_nz**: `{"add_omics": [], "cell_dim": 270, "dataset": "GDSC2", "drug_dim": 768, "drug_features": "chemberta", "featureless_dropped": true, "featureless_drugs": 41, "gene_list": "landmark_genes_reduced", "label": "AUC_curvecurator", "n_cells": 1010, "n_drugs": 246, "n_pairs": 199053, "out_name": "GDSC2_nz", "smiles_coverage": "246/246", "standardized": true}`
- **GDSC1_nz**: `{"add_omics": [], "cell_dim": 270, "dataset": "GDSC1", "drug_dim": 768, "drug_features": "chemberta", "featureless_dropped": true, "featureless_drugs": 69, "gene_list": "landmark_genes_reduced", "label": "AUC_curvecurator", "n_cells": 1010, "n_drugs": 309, "n_pairs": 252217, "out_name": "GDSC1_nz", "smiles_coverage": "309/309", "standardized": true}`
- **CTRPv2**: `{"add_omics": [], "cell_dim": 270, "dataset": "CTRPv2", "drug_dim": 768, "drug_features": "chemberta", "featureless_dropped": true, "featureless_drugs": 79, "gene_list": "landmark_genes_reduced", "label": "AUC_curvecurator", "n_cells": 1019, "n_drugs": 466, "n_pairs": 301580, "out_name": "CTRPv2", "smiles_coverage": "466/466", "standardized": true}`
- **GDSC2_PRISM**: `{"cell_dim": 270, "drug_dim": 2048, "drug_features": "morgan2048", "drugs_dropped_as_duplicate": 106, "drugs_dropped_no_smiles": 40, "gene_list": "landmark_genes_reduced", "label": "AUC", "label_norm": "zscore", "n_cells": 954, "n_drugs": 1377, "n_pairs": 554588, "out_name": "GDSC2_PRISM", "per_dataset": {"GDSC2": {"cells": 941, "drugs": 247, "pairs": 199791}, "PRISM": {"cells": 350, "drugs": 1130, "pairs": 354797}}, "smiles_comma_cleaned": 635, "smiles_coverage": "1377/1377"}`

### drevalpy package version
```
/bin/sh: 1: ./bin/eval_python: not found
```

## 3. Local-floor fold assignment and per-fold drug support (Methods II-D)

Source: `scripts/27_xs_localfloor_boot.py` and its saved outputs.

### local_floor / fold handling in the script
```
188:def local_floor(y, cells, drugs, mask, seed):
189-    """(folds, U) local-floor predictions, fitted out-of-fold within each
190-    fold's own rows (as 16 does), nan outside them."""
191-    out = np.full(mask.shape, np.nan)
192-    for j in range(mask.shape[0]):
193-        pos = np.flatnonzero(mask[j])
194-        df = pd.DataFrame({CELL: cells[pos], DRUG: drugs[pos], Y: y[pos]})
195-        out[j, pos] = m16.local_floor_preds(df, seed=seed)
196-    return out
197-
198-
199-def sqres(p, y, mask):
200-    return np.where(mask > 0, (p - y) ** 2, 0.0)
201-
202-
203-# ---------------------------------------------------------------- report
204-def run(run_dir: Path, test: str, n_boot: int, lf_seeds: int) -> dict:
205-    train, mode, models, y, cells, drugs, mask, preds, info = load_direction(run_dir, test)
206-    drug_codes, _ = pd.factorize(drugs, sort=True)
207-
208-    lf = local_floor(y, cells, drugs, mask, seed=m16.LOCAL_FLOOR_SEED)
209-    sq_f = sqres(lf, y, mask)
210-    lf_rmse = float(fold_rmse(sq_f, mask).mean())
211-    lf_seed_rmse = [lf_rmse] + [
212-        float(fold_rmse(sqres(local_floor(y, cells, drugs, mask, s), y, mask), mask).mean())
213-        for s in range(1, lf_seeds)]
214-
215-    # Best model by 16's rule: lowest transferred RMSE, excluding the floor,
216-    # and excluding feature-using models across an expression-scale mismatch.
217-    rm = {m: float(fold_rmse(sqres(preds[m], y, mask), mask).mean()) for m in models}
218-    cand = [m for m in models if m != FLOOR_MODEL
```

### Saved bootstrap outputs
```
CTRPv2_to_CCLE.json
CTRPv2_to_GDSC1.json
CTRPv2_to_GDSC2.json
GDSC1_to_GDSC2.json
GDSC2_to_GDSC1.json
```

### Per-fold rows and drug counts recorded in those outputs
- **CTRPv2_to_CCLE.json**: {"best_model": "GradientBoosting", "folds": 7, "local_floor_rmse": 0.11318994898041258, "mean_rows_per_fold": 4754.857142857143, "mode": "LPO", "n_boot": 2000, "n_cells": 474, "n_drugs": 24, "run_dir": "results/xs_20261127_1425", "scale_mismatch": false, "test": "CCLE", "train": "CTRPv2", "transferred_floor_rmse": 0.16563993050583134, "union_rows": 10622}
- **CTRPv2_to_GDSC1.json**: {"best_model": "NaiveDrugMeanPredictor", "folds": 7, "local_floor_rmse": 0.13454072321832697, "mean_rows_per_fold": 268321.4285714286, "mode": "LPO", "n_boot": 2000, "n_cells": 943, "n_drugs": 378, "run_dir": "results/xs_20261127_1425", "scale_mismatch": true, "test": "GDSC1", "train": "CTRPv2", "transferred_floor_rmse": 0.2027663179466385, "union_rows": 309868}
- **CTRPv2_to_GDSC2.json**: {"best_model": "NaiveDrugMeanPredictor", "folds": 7, "local_floor_rmse": 0.09978018874415905, "mean_rows_per_fold": 196886.2857142857, "mode": "LPO", "n_boot": 2000, "n_cells": 941, "n_drugs": 287, "run_dir": "results/xs_20261127_1425", "scale_mismatch": true, "test": "GDSC2", "train": "CTRPv2", "transferred_floor_rmse": 0.15652385659150933, "union_rows": 229168}
- **GDSC1_to_GDSC2.json**: {"best_model": "NaiveDrugMeanPredictor", "folds": 7, "local_floor_rmse": 0.0970830199864524, "mean_rows_per_fold": 150197.2857142857, "mode": "LPO", "n_boot": 2000, "n_cells": 941, "n_drugs": 287, "run_dir": "results/xs_20261203_1845", "scale_mismatch": false, "test": "GDSC2", "train": "GDSC1", "transferred_floor_rmse": 0.1576518343302468, "union_rows": 228949}
- **GDSC2_to_GDSC1.json**: {"best_model": "MultiViewXGBoost", "folds": 7, "local_floor_rmse": 0.1333517295194463, "mean_rows_per_fold": 230460.42857142858, "mode": "LPO", "n_boot": 2000, "n_cells": 943, "n_drugs": 378, "run_dir": "results/xs_20261128_0325", "scale_mismatch": false, "test": "GDSC1", "train": "GDSC2", "transferred_floor_rmse": 0.20780113280799198, "union_rows": 309596}


### Evaluation environment versions (re-checked 2026-12-16)
```
drevalpy 1.7.0
python 3.12.16
platform Linux-6.8.0-155-generic-x86_64-with-glibc2.39
```
