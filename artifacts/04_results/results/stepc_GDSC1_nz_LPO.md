# Step C vs naive floor — GDSC1_nz / LPO

_generated 2026-12-03T17:41:28+09:00 on analysis-server · 10 seeds_

각 seed는 다른 split과 다른 초기화를 쓴다. seed 간 표준편차 안쪽의
차이는 우위가 아니다. 95% 구간이 0을 포함하면 주장하지 않는다.

```
10 seed(s) for LPO: 0, 1, 2, 3, 4, 5, 6, 7, 8, 9

--- seed 0  (50,443 test rows) ---
  RMSE    naive 0.1360 -> model 0.1086   Δ -0.0274  95% CI [-0.0285, -0.0263]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.3310 -> model 0.5688   Δ +0.2378  95% CI [+0.2192, +0.2569]  P(better)=1.00  유의하게 우세
--- seed 1  (50,443 test rows) ---
  RMSE    naive 0.1355 -> model 0.1071   Δ -0.0284  95% CI [-0.0295, -0.0272]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.3340 -> model 0.5690   Δ +0.2351  95% CI [+0.2163, +0.2555]  P(better)=1.00  유의하게 우세
--- seed 2  (50,443 test rows) ---
  RMSE    naive 0.1356 -> model 0.1080   Δ -0.0276  95% CI [-0.0288, -0.0266]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.3380 -> model 0.5698   Δ +0.2319  95% CI [+0.2146, +0.2495]  P(better)=1.00  유의하게 우세
--- seed 3  (50,443 test rows) ---
  RMSE    naive 0.1367 -> model 0.1074   Δ -0.0293  95% CI [-0.0304, -0.0282]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.3293 -> model 0.5699   Δ +0.2404  95% CI [+0.2224, +0.2589]  P(better)=1.00  유의하게 우세
--- seed 4  (50,443 test rows) ---
  RMSE    naive 0.1367 -> model 0.1088   Δ -0.0279  95% CI [-0.0291, -0.0267]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.3296 -> model 0.5634   Δ +0.2338  95% CI [+0.2162, +0.2519]  P(better)=1.00  유의하게 우세
--- seed 5  (50,443 test rows) ---
  RMSE    naive 0.1357 -> model 0.1080   Δ -0.0278  95% CI [-0.0289, -0.0266]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.3196 -> model 0.5700   Δ +0.2501  95% CI [+0.2318, +0.2684]  P(better)=1.00  유의하게 우세
--- seed 6  (50,443 test rows) ---
  RMSE    naive 0.1357 -> model 0.1084   Δ -0.0273  95% CI [-0.0284, -0.0262]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.3254 -> model 0.5549   Δ +0.2296  95% CI [+0.2113, +0.2481]  P(better)=1.00  유의하게 우세
--- seed 7  (50,443 test rows) ---
  RMSE    naive 0.1363 -> model 0.1065   Δ -0.0298  95% CI [-0.0309, -0.0287]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.3279 -> model 0.5814   Δ +0.2536  95% CI [+0.2359, +0.2725]  P(better)=1.00  유의하게 우세
--- seed 8  (50,443 test rows) ---
  RMSE    naive 0.1356 -> model 0.1072   Δ -0.0283  95% CI [-0.0294, -0.0272]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.3265 -> model 0.5721   Δ +0.2459  95% CI [+0.2274, +0.2647]  P(better)=1.00  유의하게 우세
--- seed 9  (50,443 test rows) ---
  RMSE    naive 0.1366 -> model 0.1085   Δ -0.0281  95% CI [-0.0292, -0.0270]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.3280 -> model 0.5605   Δ +0.2328  95% CI [+0.2139, +0.2526]  P(better)=1.00  유의하게 우세

==============================================================================
LPO — 10개 seed 종합 (각 seed는 다른 split + 다른 초기화)
==============================================================================
  RMSE     Δ 평균 -0.0282  (seed 간 표준편차 0.0008)  모델 우세 10/10 seed  · 1-표본 t 검정 p=0.000
  drug_r   Δ 평균 +0.2391  (seed 간 표준편차 0.0083)  모델 우세 10/10 seed  · 1-표본 t 검정 p=0.000

  seed 내 bootstrap에서 유의: RMSE 10/10 · drug_r 10/10

  판정: 유의 — 모델이 floor 를 넘었다고 주장할 수 있다.
  (근거: 우세 10/10 · t p=0.000 · 부호검정 p=0.002 · seed 내 유의 10/10)

wrote $DRP_ROOT/results/stepc_GDSC1_nz_LPO/bootstrap_LPO.json
```

## 입력
```json
{
  "dataset": "GDSC1",
  "out_name": "GDSC1_nz",
  "label": "AUC_curvecurator",
  "drug_features": "chemberta",
  "gene_list": "landmark_genes_reduced",
  "add_omics": [],
  "standardized": true,
  "n_pairs": 252217,
  "n_cells": 1010,
  "n_drugs": 309,
  "cell_dim": 270,
  "drug_dim": 768,
  "smiles_coverage": "309/309",
  "featureless_drugs": 69,
  "featureless_dropped": true
}```
