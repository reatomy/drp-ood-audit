# Step C vs naive floor — GDSC2_PRISM / LDO

_generated 2026-11-26T16:07:24+09:00 on analysis-server · 10 seeds_

각 seed는 다른 split과 다른 초기화를 쓴다. seed 간 표준편차 안쪽의
차이는 우위가 아니다. 95% 구간이 0을 포함하면 주장하지 않는다.

```
10 seed(s) for LDO: 0, 1, 2, 3, 4, 5, 6, 7, 8, 9

--- seed 0  (106,521 test rows) ---
  RMSE    naive 0.9194 -> model 0.9153   Δ -0.0041  95% CI [-0.0048, -0.0034]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2839 -> model 0.2957   Δ +0.0118  95% CI [+0.0020, +0.0234]  P(better)=0.99  유의하게 우세
--- seed 1  (103,614 test rows) ---
  RMSE    naive 0.9065 -> model 0.9065   Δ +0.0000  95% CI [+0.0000, +0.0000]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2997 -> model 0.2997   Δ -0.0000  95% CI [-0.0000, +0.0000]  P(better)=0.39  불명확
--- seed 2  (114,779 test rows) ---
  RMSE    naive 1.0636 -> model 1.0636   Δ -0.0000  95% CI [-0.0000, -0.0000]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.3005 -> model 0.3005   Δ +0.0000  95% CI [+0.0000, +0.0001]  P(better)=0.99  유의하게 우세
--- seed 3  (101,502 test rows) ---
  RMSE    naive 0.9529 -> model 0.9529   Δ -0.0000  95% CI [-0.0000, +0.0000]  P(better)=0.95  불명확
  drug_r  naive 0.3035 -> model 0.3035   Δ +0.0000  95% CI [+0.0000, +0.0000]  P(better)=0.98  유의하게 우세
--- seed 4  (106,077 test rows) ---
  RMSE    naive 0.9500 -> model 0.9522   Δ +0.0022  95% CI [+0.0017, +0.0027]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2965 -> model 0.2923   Δ -0.0042  95% CI [-0.0084, +0.0001]  P(better)=0.03  불명확
--- seed 5  (109,665 test rows) ---
  RMSE    naive 1.0371 -> model 1.0371   Δ -0.0000  95% CI [-0.0000, -0.0000]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2915 -> model 0.2916   Δ +0.0000  95% CI [+0.0000, +0.0000]  P(better)=1.00  유의하게 우세
--- seed 6  (127,302 test rows) ---
  RMSE    naive 0.9330 -> model 0.9321   Δ -0.0009  95% CI [-0.0016, -0.0003]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2911 -> model 0.2828   Δ -0.0085  95% CI [-0.0147, -0.0025]  P(better)=0.01  유의하게 열세
--- seed 7  (122,018 test rows) ---
  RMSE    naive 0.9698 -> model 0.9689   Δ -0.0009  95% CI [-0.0013, -0.0005]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2875 -> model 0.2855   Δ -0.0020  95% CI [-0.0054, +0.0016]  P(better)=0.13  불명확
--- seed 8  (102,079 test rows) ---
  RMSE    naive 1.0442 -> model 1.0463   Δ +0.0021  95% CI [+0.0018, +0.0025]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.3090 -> model 0.3089   Δ -0.0000  95% CI [-0.0030, +0.0031]  P(better)=0.49  불명확
--- seed 9  (102,626 test rows) ---
  RMSE    naive 0.9584 -> model 0.9584   Δ +0.0000  95% CI [+0.0000, +0.0000]  P(better)=0.01  유의하게 열세
  drug_r  naive 0.3083 -> model 0.3083   Δ +0.0000  95% CI [+0.0000, +0.0001]  P(better)=0.98  유의하게 우세

==============================================================================
LDO — 10개 seed 종합 (각 seed는 다른 split + 다른 초기화)
==============================================================================
  RMSE     Δ 평균 -0.0002  (seed 간 표준편차 0.0017)  모델 우세 6/10 seed  · 1-표본 t 검정 p=0.776
  drug_r   Δ 평균 -0.0003  (seed 간 표준편차 0.0051)  모델 우세 5/10 seed  · 1-표본 t 검정 p=0.870

  seed 내 bootstrap에서 유의: RMSE 5/10 · drug_r 5/10

  판정: 없음 — 차이가 split·초기화 변동 안에 있다.
  (근거: 우세 6/10 · t p=0.776 · 부호검정 p=0.754 · seed 내 유의 5/10)

wrote $DRP_ROOT/results/stepc_GDSC2_PRISM_LDO_lr2e4/bootstrap_LDO.json
```

## 입력
```json
{
  "out_name": "GDSC2_PRISM",
  "label": "AUC",
  "label_norm": "zscore",
  "drug_features": "morgan2048",
  "gene_list": "landmark_genes_reduced",
  "n_pairs": 554588,
  "n_cells": 954,
  "n_drugs": 1377,
  "cell_dim": 270,
  "drug_dim": 2048,
  "smiles_coverage": "1377/1377",
  "smiles_comma_cleaned": 635,
  "per_dataset": {
    "GDSC2": {
      "pairs": 199791,
      "drugs": 247,
      "cells": 941
    },
    "PRISM": {
      "pairs": 354797,
      "drugs": 1130,
      "cells": 350
    }
  },
  "drugs_dropped_as_duplicate": 106,
  "drugs_dropped_no_smiles": 40
}```
