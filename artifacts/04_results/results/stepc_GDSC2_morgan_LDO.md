# Step C vs naive floor — GDSC2_morgan / LDO

_generated 2026-11-26T15:34:54+09:00 on analysis-server · 10 seeds_

각 seed는 다른 split과 다른 초기화를 쓴다. seed 간 표준편차 안쪽의
차이는 우위가 아니다. 95% 구간이 0을 포함하면 주장하지 않는다.

```
10 seed(s) for LDO: 0, 1, 2, 3, 4, 5, 6, 7, 8, 9

--- seed 0  (40,972 test rows) ---
  RMSE    naive 0.1389 -> model 0.1403   Δ +0.0014  95% CI [+0.0009, +0.0019]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2714 -> model 0.2314   Δ -0.0400  95% CI [-0.0853, +0.0057]  P(better)=0.05  불명확
--- seed 1  (38,255 test rows) ---
  RMSE    naive 0.1601 -> model 0.1607   Δ +0.0005  95% CI [+0.0000, +0.0010]  P(better)=0.02  유의하게 열세
  drug_r  naive 0.3439 -> model 0.2788   Δ -0.0648  95% CI [-0.1326, +0.0049]  P(better)=0.03  불명확
--- seed 2  (36,728 test rows) ---
  RMSE    naive 0.1421 -> model 0.1405   Δ -0.0016  95% CI [-0.0020, -0.0012]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2380 -> model 0.2639   Δ +0.0257  95% CI [-0.0146, +0.0680]  P(better)=0.89  불명확
--- seed 3  (40,363 test rows) ---
  RMSE    naive 0.1522 -> model 0.1499   Δ -0.0023  95% CI [-0.0027, -0.0018]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2628 -> model 0.2799   Δ +0.0172  95% CI [-0.0270, +0.0622]  P(better)=0.76  불명확
--- seed 4  (40,506 test rows) ---
  RMSE    naive 0.1479 -> model 0.1463   Δ -0.0016  95% CI [-0.0021, -0.0011]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2458 -> model 0.2627   Δ +0.0169  95% CI [-0.0469, +0.0820]  P(better)=0.69  불명확
--- seed 5  (41,235 test rows) ---
  RMSE    naive 0.1423 -> model 0.1439   Δ +0.0016  95% CI [+0.0011, +0.0021]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2084 -> model 0.1824   Δ -0.0268  95% CI [-0.0929, +0.0376]  P(better)=0.21  불명확
--- seed 6  (39,563 test rows) ---
  RMSE    naive 0.1451 -> model 0.1469   Δ +0.0017  95% CI [+0.0013, +0.0021]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2647 -> model 0.2167   Δ -0.0476  95% CI [-0.0809, -0.0128]  P(better)=0.00  유의하게 열세
--- seed 7  (70,414 test rows) ---
  RMSE    naive 0.1336 -> model 0.1355   Δ +0.0018  95% CI [+0.0017, +0.0020]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.1989 -> model 0.1771   Δ -0.0216  95% CI [-0.0413, -0.0023]  P(better)=0.01  유의하게 열세
--- seed 8  (71,416 test rows) ---
  RMSE    naive 0.1404 -> model 0.1407   Δ +0.0003  95% CI [+0.0001, +0.0004]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2321 -> model 0.2159   Δ -0.0162  95% CI [-0.0324, -0.0001]  P(better)=0.02  유의하게 열세
--- seed 9  (40,103 test rows) ---
  RMSE    naive 0.1311 -> model 0.1355   Δ +0.0044  95% CI [+0.0037, +0.0051]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2831 -> model 0.2094   Δ -0.0734  95% CI [-0.1288, -0.0112]  P(better)=0.01  유의하게 열세

==============================================================================
LDO — 10개 seed 종합 (각 seed는 다른 split + 다른 초기화)
==============================================================================
  RMSE     Δ 평균 +0.0006  (seed 간 표준편차 0.0020)  모델 우세 3/10 seed  · 1-표본 t 검정 p=0.347
  drug_r   Δ 평균 -0.0231  (seed 간 표준편차 0.0348)  모델 우세 3/10 seed  · 1-표본 t 검정 p=0.065

  seed 내 bootstrap에서 유의: RMSE 3/10 · drug_r 0/10

  판정: floor를 넘었다고 주장할 수 없다. 차이가 split·초기화 변동 안에 있다.

wrote $DRP_ROOT/results/stepc_GDSC2_morgan_LDO/bootstrap_LDO.json
```

## 입력
```json
{
  "dataset": "GDSC2",
  "out_name": "GDSC2_morgan",
  "label": "AUC_curvecurator",
  "drug_features": "morgan",
  "gene_list": "landmark_genes_reduced",
  "add_omics": [],
  "standardized": true,
  "n_pairs": 229229,
  "n_cells": 1010,
  "n_drugs": 287,
  "cell_dim": 270,
  "drug_dim": 2048,
  "smiles_coverage": "246/287"
}```
