# Step C vs naive floor — GDSC2 / LDO

_generated 2026-11-16T15:34:42+09:00 on analysis-server · 10 seeds_

각 seed는 다른 split과 다른 초기화를 쓴다. seed 간 표준편차 안쪽의
차이는 우위가 아니다. 95% 구간이 0을 포함하면 주장하지 않는다.

```
10 seed(s) for LDO: 0, 1, 2, 3, 4, 5, 6, 7, 8, 9

--- seed 0  (40,972 test rows) ---
  RMSE    naive 0.1389 -> model 0.1397   Δ +0.0008  95% CI [+0.0005, +0.0012]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2714 -> model 0.2405   Δ -0.0314  95% CI [-0.0746, +0.0098]  P(better)=0.07  불명확
--- seed 1  (38,255 test rows) ---
  RMSE    naive 0.1601 -> model 0.1614   Δ +0.0013  95% CI [+0.0008, +0.0017]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.3439 -> model 0.2492   Δ -0.0947  95% CI [-0.1761, -0.0184]  P(better)=0.01  유의하게 열세
--- seed 2  (36,728 test rows) ---
  RMSE    naive 0.1421 -> model 0.1419   Δ -0.0002  95% CI [-0.0003, -0.0002]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2380 -> model 0.2402   Δ +0.0022  95% CI [-0.0003, +0.0044]  P(better)=0.95  불명확
--- seed 3  (40,363 test rows) ---
  RMSE    naive 0.1522 -> model 0.1512   Δ -0.0010  95% CI [-0.0014, -0.0006]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2628 -> model 0.2664   Δ +0.0046  95% CI [-0.0392, +0.0515]  P(better)=0.57  불명확
--- seed 4  (40,506 test rows) ---
  RMSE    naive 0.1479 -> model 0.1514   Δ +0.0035  95% CI [+0.0031, +0.0040]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2458 -> model 0.2045   Δ -0.0422  95% CI [-0.1077, +0.0183]  P(better)=0.09  불명확
--- seed 5  (41,235 test rows) ---
  RMSE    naive 0.1423 -> model 0.1448   Δ +0.0025  95% CI [+0.0023, +0.0028]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2084 -> model 0.1693   Δ -0.0398  95% CI [-0.0688, -0.0082]  P(better)=0.01  유의하게 열세
--- seed 6  (39,563 test rows) ---
  RMSE    naive 0.1451 -> model 0.1454   Δ +0.0003  95% CI [+0.0001, +0.0005]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2647 -> model 0.2505   Δ -0.0143  95% CI [-0.0370, +0.0068]  P(better)=0.10  불명확
--- seed 7  (70,414 test rows) ---
  RMSE    naive 0.1336 -> model 0.1343   Δ +0.0007  95% CI [+0.0006, +0.0008]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.1989 -> model 0.1996   Δ +0.0009  95% CI [-0.0084, +0.0109]  P(better)=0.57  불명확
--- seed 8  (71,416 test rows) ---
  RMSE    naive 0.1404 -> model 0.1403   Δ -0.0000  95% CI [-0.0000, -0.0000]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2321 -> model 0.2328   Δ +0.0007  95% CI [-0.0007, +0.0020]  P(better)=0.84  불명확
--- seed 9  (40,103 test rows) ---
  RMSE    naive 0.1311 -> model 0.1307   Δ -0.0004  95% CI [-0.0004, -0.0003]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2831 -> model 0.2826   Δ -0.0005  95% CI [-0.0078, +0.0073]  P(better)=0.44  불명확

==============================================================================
LDO — 10개 seed 종합 (각 seed는 다른 split + 다른 초기화)
==============================================================================
  RMSE     Δ 평균 +0.0007  (seed 간 표준편차 0.0014)  모델 우세 4/10 seed  · 1-표본 t 검정 p=0.121
  drug_r   Δ 평균 -0.0214  (seed 간 표준편차 0.0313)  모델 우세 4/10 seed  · 1-표본 t 검정 p=0.059

  seed 내 bootstrap에서 유의: RMSE 4/10 · drug_r 0/10

  판정: floor를 넘었다고 주장할 수 없다. 차이가 split·초기화 변동 안에 있다.

wrote $DRP_ROOT/results/stepc_GDSC2_LDO/bootstrap_LDO.json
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
