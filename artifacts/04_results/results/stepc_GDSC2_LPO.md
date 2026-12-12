# Step C vs naive floor — GDSC2 / LPO

_generated 2026-11-16T22:03:16+09:00 on analysis-server · 10 seeds_

각 seed는 다른 split과 다른 초기화를 쓴다. seed 간 표준편차 안쪽의
차이는 우위가 아니다. 95% 구간이 0을 포함하면 주장하지 않는다.

```
10 seed(s) for LPO: 0, 1, 2, 3, 4, 5, 6, 7, 8, 9

--- seed 0  (45,846 test rows) ---
  RMSE    naive 0.1015 -> model 0.0799   Δ -0.0216  95% CI [-0.0227, -0.0206]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2515 -> model 0.5182   Δ +0.2665  95% CI [+0.2413, +0.2924]  P(better)=1.00  유의하게 우세
--- seed 1  (45,846 test rows) ---
  RMSE    naive 0.1013 -> model 0.0798   Δ -0.0215  95% CI [-0.0225, -0.0205]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2471 -> model 0.5099   Δ +0.2624  95% CI [+0.2360, +0.2884]  P(better)=1.00  유의하게 우세
--- seed 2  (45,846 test rows) ---
  RMSE    naive 0.1020 -> model 0.0806   Δ -0.0214  95% CI [-0.0223, -0.0204]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2514 -> model 0.5196   Δ +0.2678  95% CI [+0.2412, +0.2955]  P(better)=1.00  유의하게 우세
--- seed 3  (45,846 test rows) ---
  RMSE    naive 0.1004 -> model 0.0797   Δ -0.0207  95% CI [-0.0217, -0.0197]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2484 -> model 0.5179   Δ +0.2691  95% CI [+0.2437, +0.2971]  P(better)=1.00  유의하게 우세
--- seed 4  (45,846 test rows) ---
  RMSE    naive 0.1014 -> model 0.0798   Δ -0.0216  95% CI [-0.0227, -0.0206]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2480 -> model 0.5301   Δ +0.2824  95% CI [+0.2547, +0.3104]  P(better)=1.00  유의하게 우세
--- seed 5  (45,846 test rows) ---
  RMSE    naive 0.1011 -> model 0.0785   Δ -0.0226  95% CI [-0.0236, -0.0215]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2488 -> model 0.5219   Δ +0.2731  95% CI [+0.2467, +0.3008]  P(better)=1.00  유의하게 우세
--- seed 6  (45,846 test rows) ---
  RMSE    naive 0.1004 -> model 0.0800   Δ -0.0205  95% CI [-0.0214, -0.0195]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2560 -> model 0.5181   Δ +0.2623  95% CI [+0.2360, +0.2881]  P(better)=1.00  유의하게 우세
--- seed 7  (45,846 test rows) ---
  RMSE    naive 0.1017 -> model 0.0800   Δ -0.0218  95% CI [-0.0228, -0.0207]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2441 -> model 0.5188   Δ +0.2745  95% CI [+0.2480, +0.3017]  P(better)=1.00  유의하게 우세
--- seed 8  (45,846 test rows) ---
  RMSE    naive 0.1015 -> model 0.0795   Δ -0.0220  95% CI [-0.0231, -0.0210]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2471 -> model 0.5271   Δ +0.2799  95% CI [+0.2529, +0.3087]  P(better)=1.00  유의하게 우세
--- seed 9  (45,846 test rows) ---
  RMSE    naive 0.1011 -> model 0.0803   Δ -0.0207  95% CI [-0.0217, -0.0197]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2458 -> model 0.5170   Δ +0.2717  95% CI [+0.2442, +0.2996]  P(better)=1.00  유의하게 우세

==============================================================================
LPO — 10개 seed 종합 (각 seed는 다른 split + 다른 초기화)
==============================================================================
  RMSE     Δ 평균 -0.0214  (seed 간 표준편차 0.0006)  모델 우세 10/10 seed  · 1-표본 t 검정 p=0.000
  drug_r   Δ 평균 +0.2710  (seed 간 표준편차 0.0067)  모델 우세 10/10 seed  · 1-표본 t 검정 p=0.000

  seed 내 bootstrap에서 유의: RMSE 10/10 · drug_r 10/10

  판정: 모델이 floor를 넘었다고 주장할 수 있다.

wrote $DRP_ROOT/results/stepc_GDSC2_LPO/bootstrap_LPO.json
```

## 입력
```json
{
  "dataset": "GDSC2",
  "label": "AUC_curvecurator",
  "drug_features": "chemberta",
  "gene_list": "landmark_genes_reduced",
  "add_omics": [],
  "standardized": true,
  "n_pairs": 229229,
  "n_cells": 1010,
  "n_drugs": 287,
  "cell_dim": 270,
  "drug_dim": 768,
  "smiles_coverage": "246/287"
}```
