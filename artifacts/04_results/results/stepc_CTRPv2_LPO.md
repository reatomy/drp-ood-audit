# Step C vs naive floor — CTRPv2 / LPO

_generated 2026-11-27T14:55:35+09:00 on analysis-server · 10 seeds_

각 seed는 다른 split과 다른 초기화를 쓴다. seed 간 표준편차 안쪽의
차이는 우위가 아니다. 95% 구간이 0을 포함하면 주장하지 않는다.

```
10 seed(s) for LPO: 0, 1, 2, 3, 4, 5, 6, 7, 8, 9

--- seed 0  (60,316 test rows) ---
  RMSE    naive 0.1072 -> model 0.0804   Δ -0.0268  95% CI [-0.0277, -0.0258]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.3734 -> model 0.6538   Δ +0.2802  95% CI [+0.2630, +0.2986]  P(better)=1.00  유의하게 우세
--- seed 1  (60,316 test rows) ---
  RMSE    naive 0.1075 -> model 0.0808   Δ -0.0267  95% CI [-0.0276, -0.0258]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.3782 -> model 0.6462   Δ +0.2680  95% CI [+0.2498, +0.2851]  P(better)=1.00  유의하게 우세
--- seed 2  (60,316 test rows) ---
  RMSE    naive 0.1082 -> model 0.0806   Δ -0.0276  95% CI [-0.0286, -0.0267]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.3672 -> model 0.6562   Δ +0.2894  95% CI [+0.2713, +0.3084]  P(better)=1.00  유의하게 우세
--- seed 3  (60,316 test rows) ---
  RMSE    naive 0.1067 -> model 0.0798   Δ -0.0269  95% CI [-0.0278, -0.0260]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.3632 -> model 0.6549   Δ +0.2918  95% CI [+0.2735, +0.3101]  P(better)=1.00  유의하게 우세
--- seed 4  (60,316 test rows) ---
  RMSE    naive 0.1068 -> model 0.0803   Δ -0.0265  95% CI [-0.0275, -0.0256]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.3677 -> model 0.6485   Δ +0.2812  95% CI [+0.2632, +0.3002]  P(better)=1.00  유의하게 우세
--- seed 5  (60,316 test rows) ---
  RMSE    naive 0.1070 -> model 0.0795   Δ -0.0275  95% CI [-0.0284, -0.0266]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.3680 -> model 0.6561   Δ +0.2881  95% CI [+0.2704, +0.3067]  P(better)=1.00  유의하게 우세
--- seed 6  (60,316 test rows) ---
  RMSE    naive 0.1062 -> model 0.0809   Δ -0.0254  95% CI [-0.0263, -0.0244]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.3707 -> model 0.6464   Δ +0.2757  95% CI [+0.2578, +0.2943]  P(better)=1.00  유의하게 우세
--- seed 7  (60,316 test rows) ---
  RMSE    naive 0.1070 -> model 0.0789   Δ -0.0281  95% CI [-0.0290, -0.0272]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.3712 -> model 0.6566   Δ +0.2851  95% CI [+0.2665, +0.3042]  P(better)=1.00  유의하게 우세
--- seed 8  (60,316 test rows) ---
  RMSE    naive 0.1072 -> model 0.0801   Δ -0.0271  95% CI [-0.0281, -0.0262]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.3713 -> model 0.6467   Δ +0.2754  95% CI [+0.2573, +0.2936]  P(better)=1.00  유의하게 우세
--- seed 9  (60,316 test rows) ---
  RMSE    naive 0.1075 -> model 0.0806   Δ -0.0269  95% CI [-0.0278, -0.0259]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.3693 -> model 0.6544   Δ +0.2855  95% CI [+0.2665, +0.3037]  P(better)=1.00  유의하게 우세

==============================================================================
LPO — 10개 seed 종합 (각 seed는 다른 split + 다른 초기화)
==============================================================================
  RMSE     Δ 평균 -0.0269  (seed 간 표준편차 0.0007)  모델 우세 10/10 seed  · 1-표본 t 검정 p=0.000
  drug_r   Δ 평균 +0.2819  (seed 간 표준편차 0.0074)  모델 우세 10/10 seed  · 1-표본 t 검정 p=0.000

  seed 내 bootstrap에서 유의: RMSE 10/10 · drug_r 10/10

  판정: 유의 — 모델이 floor 를 넘었다고 주장할 수 있다.
  (근거: 우세 10/10 · t p=0.000 · 부호검정 p=0.002 · seed 내 유의 10/10)

wrote $DRP_ROOT/results/stepc_CTRPv2_LPO/bootstrap_LPO.json
```

## 입력
```json
{
  "dataset": "CTRPv2",
  "out_name": "CTRPv2",
  "label": "AUC_curvecurator",
  "drug_features": "chemberta",
  "gene_list": "landmark_genes_reduced",
  "add_omics": [],
  "standardized": true,
  "n_pairs": 301580,
  "n_cells": 1019,
  "n_drugs": 466,
  "cell_dim": 270,
  "drug_dim": 768,
  "smiles_coverage": "466/466",
  "featureless_drugs": 79,
  "featureless_dropped": true
}```
