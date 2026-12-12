# Step C vs naive floor — GDSC2_nz / LDO

_generated 2026-11-30T16:01:38+09:00 on analysis-server · 10 seeds_

각 seed는 다른 split과 다른 초기화를 쓴다. seed 간 표준편차 안쪽의
차이는 우위가 아니다. 95% 구간이 0을 포함하면 주장하지 않는다.

```
10 seed(s) for LDO: 0, 1, 2, 3, 4, 5, 6, 7, 8, 9

--- seed 0  (38,671 test rows) ---
  RMSE    naive 0.1304 -> model 0.1333   Δ +0.0029  95% CI [+0.0024, +0.0035]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2724 -> model 0.2394   Δ -0.0333  95% CI [-0.0829, +0.0152]  P(better)=0.09  불명확
--- seed 1  (40,288 test rows) ---
  RMSE    naive 0.1520 -> model 0.1519   Δ -0.0002  95% CI [-0.0002, -0.0001]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2476 -> model 0.2465   Δ -0.0011  95% CI [-0.0102, +0.0079]  P(better)=0.42  불명확
--- seed 2  (39,717 test rows) ---
  RMSE    naive 0.1389 -> model 0.1396   Δ +0.0007  95% CI [+0.0003, +0.0010]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2657 -> model 0.2193   Δ -0.0467  95% CI [-0.1072, +0.0124]  P(better)=0.06  불명확
--- seed 3  (39,894 test rows) ---
  RMSE    naive 0.1302 -> model 0.1335   Δ +0.0034  95% CI [+0.0029, +0.0039]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2503 -> model 0.2008   Δ -0.0496  95% CI [-0.0898, -0.0129]  P(better)=0.00  유의하게 열세
--- seed 4  (39,438 test rows) ---
  RMSE    naive 0.1275 -> model 0.1274   Δ -0.0001  95% CI [-0.0001, -0.0001]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2733 -> model 0.2727   Δ -0.0006  95% CI [-0.0058, +0.0045]  P(better)=0.40  불명확
--- seed 5  (39,866 test rows) ---
  RMSE    naive 0.1425 -> model 0.1425   Δ -0.0000  95% CI [-0.0001, -0.0000]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2711 -> model 0.2718   Δ +0.0007  95% CI [-0.0019, +0.0034]  P(better)=0.70  불명확
--- seed 6  (39,938 test rows) ---
  RMSE    naive 0.1504 -> model 0.1534   Δ +0.0031  95% CI [+0.0025, +0.0035]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2439 -> model 0.2349   Δ -0.0086  95% CI [-0.0643, +0.0388]  P(better)=0.39  불명확
--- seed 7  (38,847 test rows) ---
  RMSE    naive 0.1620 -> model 0.1618   Δ -0.0002  95% CI [-0.0003, -0.0001]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2640 -> model 0.2646   Δ +0.0007  95% CI [-0.0113, +0.0140]  P(better)=0.54  불명확
--- seed 8  (40,187 test rows) ---
  RMSE    naive 0.1547 -> model 0.1574   Δ +0.0027  95% CI [+0.0023, +0.0031]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.3015 -> model 0.2681   Δ -0.0334  95% CI [-0.0731, +0.0027]  P(better)=0.04  불명확
--- seed 9  (37,461 test rows) ---
  RMSE    naive 0.1507 -> model 0.1509   Δ +0.0002  95% CI [-0.0000, +0.0005]  P(better)=0.05  불명확
  drug_r  naive 0.2424 -> model 0.2449   Δ +0.0030  95% CI [-0.0327, +0.0386]  P(better)=0.57  불명확

==============================================================================
LDO — 10개 seed 종합 (각 seed는 다른 split + 다른 초기화)
==============================================================================
  RMSE     Δ 평균 +0.0012  (seed 간 표준편차 0.0015)  모델 우세 4/10 seed  · 1-표본 t 검정 p=0.032
  drug_r   Δ 평균 -0.0169  (seed 간 표준편차 0.0212)  모델 우세 3/10 seed  · 1-표본 t 검정 p=0.033

  seed 내 bootstrap에서 유의: RMSE 4/10 · drug_r 0/10

  판정: 없음 — 차이가 split·초기화 변동 안에 있다.
  (근거: 우세 4/10 · t p=0.032 · 부호검정 p=0.754 · seed 내 유의 4/10)

wrote $DRP_ROOT/results/stepc_GDSC2_nz_LDO/bootstrap_LDO.json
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
