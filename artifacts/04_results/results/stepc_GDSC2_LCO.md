# Step C vs naive floor — GDSC2 / LCO

_generated 2026-11-16T22:10:02+09:00 on analysis-server · 10 seeds_

각 seed는 다른 split과 다른 초기화를 쓴다. seed 간 표준편차 안쪽의
차이는 우위가 아니다. 95% 구간이 0을 포함하면 주장하지 않는다.

```
10 seed(s) for LCO: 0, 1, 2, 3, 4, 5, 6, 7, 8, 9

--- seed 0  (45,798 test rows) ---
  RMSE    naive 0.1068 -> model 0.1035   Δ -0.0033  95% CI [-0.0039, -0.0027]  P(better)=1.00  유의하게 우세
  drug_r  naive nan -> model 0.1325   Δ +nan  95% CI [+nan, +nan]  P(better)=0.00  불명확
--- seed 1  (45,175 test rows) ---
  RMSE    naive 0.1062 -> model 0.1003   Δ -0.0059  95% CI [-0.0066, -0.0052]  P(better)=1.00  유의하게 우세
  drug_r  naive nan -> model 0.1817   Δ +nan  95% CI [+nan, +nan]  P(better)=0.00  불명확
--- seed 2  (45,495 test rows) ---
  RMSE    naive 0.1052 -> model 0.1021   Δ -0.0031  95% CI [-0.0039, -0.0023]  P(better)=1.00  유의하게 우세
  drug_r  naive nan -> model 0.2156   Δ +nan  95% CI [+nan, +nan]  P(better)=0.00  불명확
--- seed 3  (44,792 test rows) ---
  RMSE    naive 0.1077 -> model 0.1014   Δ -0.0063  95% CI [-0.0073, -0.0054]  P(better)=1.00  유의하게 우세
  drug_r  naive nan -> model 0.2237   Δ +nan  95% CI [+nan, +nan]  P(better)=0.00  불명확
--- seed 4  (44,991 test rows) ---
  RMSE    naive 0.1051 -> model 0.1006   Δ -0.0045  95% CI [-0.0054, -0.0037]  P(better)=1.00  유의하게 우세
  drug_r  naive nan -> model 0.2101   Δ +nan  95% CI [+nan, +nan]  P(better)=0.00  불명확
--- seed 5  (45,527 test rows) ---
  RMSE    naive 0.1037 -> model 0.0982   Δ -0.0056  95% CI [-0.0063, -0.0048]  P(better)=1.00  유의하게 우세
  drug_r  naive nan -> model 0.1899   Δ +nan  95% CI [+nan, +nan]  P(better)=0.00  불명확
--- seed 6  (46,556 test rows) ---
  RMSE    naive 0.1058 -> model 0.0997   Δ -0.0061  95% CI [-0.0070, -0.0054]  P(better)=1.00  유의하게 우세
  drug_r  naive nan -> model 0.2114   Δ +nan  95% CI [+nan, +nan]  P(better)=0.00  불명확
--- seed 7  (46,220 test rows) ---
  RMSE    naive 0.1056 -> model 0.1007   Δ -0.0048  95% CI [-0.0056, -0.0041]  P(better)=1.00  유의하게 우세
  drug_r  naive nan -> model 0.1678   Δ +nan  95% CI [+nan, +nan]  P(better)=0.00  불명확
--- seed 8  (46,110 test rows) ---
  RMSE    naive 0.1061 -> model 0.1003   Δ -0.0059  95% CI [-0.0065, -0.0052]  P(better)=1.00  유의하게 우세
  drug_r  naive nan -> model 0.1966   Δ +nan  95% CI [+nan, +nan]  P(better)=0.00  불명확
--- seed 9  (45,829 test rows) ---
  RMSE    naive 0.1065 -> model 0.1005   Δ -0.0061  95% CI [-0.0068, -0.0054]  P(better)=1.00  유의하게 우세
  drug_r  naive nan -> model 0.2002   Δ +nan  95% CI [+nan, +nan]  P(better)=0.00  불명확

==============================================================================
LCO — 10개 seed 종합 (각 seed는 다른 split + 다른 초기화)
==============================================================================
  RMSE     Δ 평균 -0.0052  (seed 간 표준편차 0.0012)  모델 우세 10/10 seed  · 1-표본 t 검정 p=0.000
  drug_r   Δ 평균 +nan  (seed 간 표준편차 nan)  모델 우세 0/10 seed  · 1-표본 t 검정 p=nan

  seed 내 bootstrap에서 유의: RMSE 10/10 · drug_r 0/10

  판정: 모델이 floor를 넘었다고 주장할 수 있다.

wrote $DRP_ROOT/results/stepc_GDSC2_LCO/bootstrap_LCO.json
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
