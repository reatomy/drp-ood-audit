# Step C vs naive floor — GDSC2_nz / LPO

_generated 2026-11-30T16:14:36+09:00 on analysis-server · 10 seeds_

각 seed는 다른 split과 다른 초기화를 쓴다. seed 간 표준편차 안쪽의
차이는 우위가 아니다. 95% 구간이 0을 포함하면 주장하지 않는다.

```
10 seed(s) for LPO: 0, 1, 2, 3, 4, 5, 6, 7, 8, 9

--- seed 0  (39,811 test rows) ---
  RMSE    naive 0.1029 -> model 0.0785   Δ -0.0243  95% CI [-0.0255, -0.0232]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2581 -> model 0.5598   Δ +0.3016  95% CI [+0.2742, +0.3292]  P(better)=1.00  유의하게 우세
--- seed 1  (39,811 test rows) ---
  RMSE    naive 0.1029 -> model 0.0789   Δ -0.0240  95% CI [-0.0251, -0.0229]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2529 -> model 0.5668   Δ +0.3136  95% CI [+0.2880, +0.3408]  P(better)=1.00  유의하게 우세
--- seed 2  (39,811 test rows) ---
  RMSE    naive 0.1036 -> model 0.0792   Δ -0.0245  95% CI [-0.0256, -0.0233]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2585 -> model 0.5554   Δ +0.2964  95% CI [+0.2695, +0.3259]  P(better)=1.00  유의하게 우세
--- seed 3  (39,811 test rows) ---
  RMSE    naive 0.1036 -> model 0.0793   Δ -0.0243  95% CI [-0.0254, -0.0232]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2570 -> model 0.5711   Δ +0.3141  95% CI [+0.2854, +0.3424]  P(better)=1.00  유의하게 우세
--- seed 4  (39,811 test rows) ---
  RMSE    naive 0.1032 -> model 0.0785   Δ -0.0246  95% CI [-0.0258, -0.0236]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2596 -> model 0.5673   Δ +0.3072  95% CI [+0.2796, +0.3332]  P(better)=1.00  유의하게 우세
--- seed 5  (39,811 test rows) ---
  RMSE    naive 0.1036 -> model 0.0781   Δ -0.0255  95% CI [-0.0266, -0.0243]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2465 -> model 0.5648   Δ +0.3181  95% CI [+0.2879, +0.3477]  P(better)=1.00  유의하게 우세
--- seed 6  (39,811 test rows) ---
  RMSE    naive 0.1031 -> model 0.0787   Δ -0.0243  95% CI [-0.0254, -0.0232]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2582 -> model 0.5720   Δ +0.3140  95% CI [+0.2850, +0.3429]  P(better)=1.00  유의하게 우세
--- seed 7  (39,811 test rows) ---
  RMSE    naive 0.1040 -> model 0.0787   Δ -0.0253  95% CI [-0.0265, -0.0241]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2468 -> model 0.5552   Δ +0.3088  95% CI [+0.2811, +0.3367]  P(better)=1.00  유의하게 우세
--- seed 8  (39,811 test rows) ---
  RMSE    naive 0.1038 -> model 0.0799   Δ -0.0239  95% CI [-0.0251, -0.0228]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2522 -> model 0.5463   Δ +0.2938  95% CI [+0.2639, +0.3252]  P(better)=1.00  유의하게 우세
--- seed 9  (39,811 test rows) ---
  RMSE    naive 0.1035 -> model 0.0792   Δ -0.0244  95% CI [-0.0256, -0.0232]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2485 -> model 0.5565   Δ +0.3081  95% CI [+0.2805, +0.3357]  P(better)=1.00  유의하게 우세

==============================================================================
LPO — 10개 seed 종합 (각 seed는 다른 split + 다른 초기화)
==============================================================================
  RMSE     Δ 평균 -0.0245  (seed 간 표준편차 0.0005)  모델 우세 10/10 seed  · 1-표본 t 검정 p=0.000
  drug_r   Δ 평균 +0.3077  (seed 간 표준편차 0.0079)  모델 우세 10/10 seed  · 1-표본 t 검정 p=0.000

  seed 내 bootstrap에서 유의: RMSE 10/10 · drug_r 10/10

  판정: 유의 — 모델이 floor 를 넘었다고 주장할 수 있다.
  (근거: 우세 10/10 · t p=0.000 · 부호검정 p=0.002 · seed 내 유의 10/10)

wrote $DRP_ROOT/results/stepc_GDSC2_nz_LPO/bootstrap_LPO.json
```

## 입력
```json
{
  "dataset": "GDSC2",
  "out_name": "GDSC2_nz",
  "label": "AUC_curvecurator",
  "drug_features": "chemberta",
  "gene_list": "landmark_genes_reduced",
  "add_omics": [],
  "standardized": true,
  "n_pairs": 199053,
  "n_cells": 1010,
  "n_drugs": 246,
  "cell_dim": 270,
  "drug_dim": 768,
  "smiles_coverage": "246/246",
  "featureless_drugs": 41,
  "featureless_dropped": true
}```
