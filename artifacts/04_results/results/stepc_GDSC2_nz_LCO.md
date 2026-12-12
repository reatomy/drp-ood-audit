# Step C vs naive floor — GDSC2_nz / LCO

_generated 2026-11-30T15:57:27+09:00 on analysis-server · 10 seeds_

각 seed는 다른 split과 다른 초기화를 쓴다. seed 간 표준편차 안쪽의
차이는 우위가 아니다. 95% 구간이 0을 포함하면 주장하지 않는다.

```
10 seed(s) for LCO: 0, 1, 2, 3, 4, 5, 6, 7, 8, 9

--- seed 0  (39,744 test rows) ---
  RMSE    naive 0.1088 -> model 0.1044   Δ -0.0044  95% CI [-0.0049, -0.0038]  P(better)=1.00  유의하게 우세
  drug_r  model 0.1671  ·  naive 는 정의되지 않음 (그룹 내 예측이 상수) → 비교 불가
--- seed 1  (39,306 test rows) ---
  RMSE    naive 0.1081 -> model 0.1019   Δ -0.0062  95% CI [-0.0070, -0.0054]  P(better)=1.00  유의하게 우세
  drug_r  model 0.2248  ·  naive 는 정의되지 않음 (그룹 내 예측이 상수) → 비교 불가
--- seed 2  (39,556 test rows) ---
  RMSE    naive 0.1072 -> model 0.1032   Δ -0.0041  95% CI [-0.0050, -0.0031]  P(better)=1.00  유의하게 우세
  drug_r  model 0.2424  ·  naive 는 정의되지 않음 (그룹 내 예측이 상수) → 비교 불가
--- seed 3  (39,076 test rows) ---
  RMSE    naive 0.1100 -> model 0.1025   Δ -0.0075  95% CI [-0.0084, -0.0065]  P(better)=1.00  유의하게 우세
  drug_r  model 0.2343  ·  naive 는 정의되지 않음 (그룹 내 예측이 상수) → 비교 불가
--- seed 4  (39,301 test rows) ---
  RMSE    naive 0.1071 -> model 0.1000   Δ -0.0071  95% CI [-0.0079, -0.0062]  P(better)=1.00  유의하게 우세
  drug_r  model 0.2534  ·  naive 는 정의되지 않음 (그룹 내 예측이 상수) → 비교 불가
--- seed 5  (39,611 test rows) ---
  RMSE    naive 0.1057 -> model 0.1014   Δ -0.0043  95% CI [-0.0050, -0.0037]  P(better)=1.00  유의하게 우세
  drug_r  model 0.1503  ·  naive 는 정의되지 않음 (그룹 내 예측이 상수) → 비교 불가
--- seed 6  (40,282 test rows) ---
  RMSE    naive 0.1081 -> model 0.1014   Δ -0.0067  95% CI [-0.0076, -0.0058]  P(better)=1.00  유의하게 우세
  drug_r  model 0.2343  ·  naive 는 정의되지 않음 (그룹 내 예측이 상수) → 비교 불가
--- seed 7  (39,913 test rows) ---
  RMSE    naive 0.1077 -> model 0.0999   Δ -0.0079  95% CI [-0.0088, -0.0070]  P(better)=1.00  유의하게 우세
  drug_r  model 0.2429  ·  naive 는 정의되지 않음 (그룹 내 예측이 상수) → 비교 불가
--- seed 8  (39,930 test rows) ---
  RMSE    naive 0.1077 -> model 0.1021   Δ -0.0057  95% CI [-0.0065, -0.0048]  P(better)=1.00  유의하게 우세
  drug_r  model 0.2190  ·  naive 는 정의되지 않음 (그룹 내 예측이 상수) → 비교 불가
--- seed 9  (39,861 test rows) ---
  RMSE    naive 0.1084 -> model 0.1023   Δ -0.0061  95% CI [-0.0069, -0.0053]  P(better)=1.00  유의하게 우세
  drug_r  model 0.2187  ·  naive 는 정의되지 않음 (그룹 내 예측이 상수) → 비교 불가

==============================================================================
LCO — 10개 seed 종합 (각 seed는 다른 split + 다른 초기화)
==============================================================================
  RMSE     Δ 평균 -0.0060  (seed 간 표준편차 0.0014)  모델 우세 10/10 seed  · 1-표본 t 검정 p=0.000
  drug_r   비교 불가 — 모든 seed 에서 naive 쪽이 정의되지 않았다 (그룹 내 예측이 상수)

  seed 내 bootstrap에서 유의: RMSE 10/10 · drug_r 0/10

  판정: 유의 — 모델이 floor 를 넘었다고 주장할 수 있다.
  (근거: 우세 10/10 · t p=0.000 · 부호검정 p=0.002 · seed 내 유의 10/10)

wrote $DRP_ROOT/results/stepc_GDSC2_nz_LCO/bootstrap_LCO.json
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
