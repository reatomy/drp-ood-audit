# Step C vs naive floor — GDSC2_nz / LDO

_generated 2026-11-30T17:00:03+09:00 on analysis-server · 30 seeds_

각 seed는 다른 split과 다른 초기화를 쓴다. seed 간 표준편차 안쪽의
차이는 우위가 아니다. 95% 구간이 0을 포함하면 주장하지 않는다.

```
30 seed(s) for LDO: 0, 1, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 2, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 3, 4, 5, 6, 7, 8, 9

--- seed 0  (40,958 test rows) ---
  RMSE    naive 0.1376 -> model 0.1372   Δ -0.0003  95% CI [-0.0004, -0.0003]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2803 -> model 0.2800   Δ -0.0003  95% CI [-0.0074, +0.0063]  P(better)=0.48  불명확
--- seed 1  (40,533 test rows) ---
  RMSE    naive 0.1596 -> model 0.1585   Δ -0.0011  95% CI [-0.0013, -0.0010]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.3136 -> model 0.3130   Δ -0.0005  95% CI [-0.0100, +0.0090]  P(better)=0.45  불명확
--- seed 10  (39,252 test rows) ---
  RMSE    naive 0.1368 -> model 0.1367   Δ -0.0001  95% CI [-0.0002, -0.0000]  P(better)=0.98  유의하게 우세
  drug_r  naive 0.2607 -> model 0.2671   Δ +0.0065  95% CI [-0.0010, +0.0134]  P(better)=0.96  불명확
--- seed 11  (40,233 test rows) ---
  RMSE    naive 0.1180 -> model 0.1180   Δ -0.0000  95% CI [-0.0002, +0.0002]  P(better)=0.59  불명확
  drug_r  naive 0.2913 -> model 0.2752   Δ -0.0164  95% CI [-0.0388, +0.0051]  P(better)=0.07  불명확
--- seed 12  (39,191 test rows) ---
  RMSE    naive 0.1852 -> model 0.1852   Δ -0.0000  95% CI [-0.0001, +0.0001]  P(better)=0.51  불명확
  drug_r  naive 0.1898 -> model 0.1901   Δ +0.0000  95% CI [-0.0153, +0.0149]  P(better)=0.50  불명확
--- seed 13  (39,956 test rows) ---
  RMSE    naive 0.1604 -> model 0.1606   Δ +0.0002  95% CI [+0.0001, +0.0003]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.3110 -> model 0.3117   Δ +0.0008  95% CI [-0.0058, +0.0082]  P(better)=0.58  불명확
--- seed 14  (38,270 test rows) ---
  RMSE    naive 0.1307 -> model 0.1306   Δ -0.0001  95% CI [-0.0004, +0.0002]  P(better)=0.68  불명확
  drug_r  naive 0.2693 -> model 0.2660   Δ -0.0031  95% CI [-0.0332, +0.0260]  P(better)=0.42  불명확
--- seed 15  (39,853 test rows) ---
  RMSE    naive 0.1432 -> model 0.1430   Δ -0.0001  95% CI [-0.0002, -0.0000]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2748 -> model 0.2722   Δ -0.0026  95% CI [-0.0124, +0.0073]  P(better)=0.29  불명확
--- seed 16  (37,967 test rows) ---
  RMSE    naive 0.1426 -> model 0.1426   Δ +0.0000  95% CI [-0.0001, +0.0001]  P(better)=0.46  불명확
  drug_r  naive 0.2303 -> model 0.2282   Δ -0.0023  95% CI [-0.0099, +0.0053]  P(better)=0.29  불명확
--- seed 17  (43,194 test rows) ---
  RMSE    naive 0.1435 -> model 0.1457   Δ +0.0022  95% CI [+0.0018, +0.0026]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2368 -> model 0.1960   Δ -0.0406  95% CI [-0.0932, +0.0151]  P(better)=0.08  불명확
--- seed 18  (37,671 test rows) ---
  RMSE    naive 0.1438 -> model 0.1437   Δ -0.0001  95% CI [-0.0003, +0.0001]  P(better)=0.83  불명확
  drug_r  naive 0.2239 -> model 0.2135   Δ -0.0105  95% CI [-0.0512, +0.0262]  P(better)=0.31  불명확
--- seed 19  (37,984 test rows) ---
  RMSE    naive 0.1362 -> model 0.1359   Δ -0.0002  95% CI [-0.0003, -0.0002]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2061 -> model 0.2121   Δ +0.0059  95% CI [+0.0012, +0.0105]  P(better)=0.99  유의하게 우세
--- seed 2  (36,927 test rows) ---
  RMSE    naive 0.1370 -> model 0.1372   Δ +0.0003  95% CI [-0.0000, +0.0005]  P(better)=0.03  불명확
  drug_r  naive 0.2302 -> model 0.2155   Δ -0.0145  95% CI [-0.0401, +0.0056]  P(better)=0.09  불명확
--- seed 20  (40,123 test rows) ---
  RMSE    naive 0.1383 -> model 0.1429   Δ +0.0046  95% CI [+0.0039, +0.0052]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2310 -> model 0.2158   Δ -0.0149  95% CI [-0.0494, +0.0178]  P(better)=0.20  불명확
--- seed 21  (40,187 test rows) ---
  RMSE    naive 0.1446 -> model 0.1484   Δ +0.0037  95% CI [+0.0031, +0.0043]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2498 -> model 0.2097   Δ -0.0405  95% CI [-0.0935, +0.0086]  P(better)=0.05  불명확
--- seed 22  (40,297 test rows) ---
  RMSE    naive 0.1388 -> model 0.1446   Δ +0.0058  95% CI [+0.0051, +0.0066]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2398 -> model 0.1955   Δ -0.0437  95% CI [-0.1030, +0.0162]  P(better)=0.09  불명확
--- seed 23  (40,158 test rows) ---
  RMSE    naive 0.1320 -> model 0.1318   Δ -0.0002  95% CI [-0.0003, -0.0002]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2052 -> model 0.2042   Δ -0.0010  95% CI [-0.0077, +0.0060]  P(better)=0.38  불명확
--- seed 24  (40,746 test rows) ---
  RMSE    naive 0.1409 -> model 0.1412   Δ +0.0003  95% CI [+0.0001, +0.0004]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2567 -> model 0.2477   Δ -0.0088  95% CI [-0.0230, +0.0045]  P(better)=0.09  불명확
--- seed 25  (39,596 test rows) ---
  RMSE    naive 0.1359 -> model 0.1359   Δ -0.0000  95% CI [-0.0001, +0.0000]  P(better)=0.92  불명확
  drug_r  naive 0.2218 -> model 0.2194   Δ -0.0025  95% CI [-0.0070, +0.0018]  P(better)=0.13  불명확
--- seed 26  (43,482 test rows) ---
  RMSE    naive 0.1812 -> model 0.1808   Δ -0.0004  95% CI [-0.0005, -0.0004]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2839 -> model 0.2820   Δ -0.0019  95% CI [-0.0113, +0.0069]  P(better)=0.35  불명확
--- seed 27  (46,372 test rows) ---
  RMSE    naive 0.1398 -> model 0.1397   Δ -0.0001  95% CI [-0.0002, -0.0000]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2705 -> model 0.2688   Δ -0.0016  95% CI [-0.0129, +0.0093]  P(better)=0.40  불명확
--- seed 28  (38,172 test rows) ---
  RMSE    naive 0.1412 -> model 0.1412   Δ +0.0000  95% CI [-0.0000, +0.0001]  P(better)=0.07  불명확
  drug_r  naive 0.1832 -> model 0.1811   Δ -0.0021  95% CI [-0.0053, +0.0010]  P(better)=0.09  불명확
--- seed 29  (41,961 test rows) ---
  RMSE    naive 0.1423 -> model 0.1424   Δ +0.0001  95% CI [+0.0000, +0.0002]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.1803 -> model 0.1699   Δ -0.0102  95% CI [-0.0179, -0.0032]  P(better)=0.00  유의하게 열세
--- seed 3  (41,154 test rows) ---
  RMSE    naive 0.1507 -> model 0.1518   Δ +0.0012  95% CI [+0.0007, +0.0017]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2723 -> model 0.2278   Δ -0.0451  95% CI [-0.0968, +0.0066]  P(better)=0.04  불명확
--- seed 4  (40,898 test rows) ---
  RMSE    naive 0.1443 -> model 0.1440   Δ -0.0003  95% CI [-0.0007, +0.0000]  P(better)=0.96  불명확
  drug_r  naive 0.2737 -> model 0.2535   Δ -0.0206  95% CI [-0.0710, +0.0278]  P(better)=0.22  불명확
--- seed 5  (42,485 test rows) ---
  RMSE    naive 0.1466 -> model 0.1465   Δ -0.0001  95% CI [-0.0003, +0.0001]  P(better)=0.89  불명확
  drug_r  naive 0.2292 -> model 0.2020   Δ -0.0269  95% CI [-0.0502, -0.0031]  P(better)=0.01  유의하게 열세
--- seed 6  (39,356 test rows) ---
  RMSE    naive 0.1481 -> model 0.1483   Δ +0.0002  95% CI [-0.0000, +0.0003]  P(better)=0.06  불명확
  drug_r  naive 0.2564 -> model 0.2408   Δ -0.0158  95% CI [-0.0361, +0.0035]  P(better)=0.06  불명확
--- seed 7  (39,134 test rows) ---
  RMSE    naive 0.1363 -> model 0.1369   Δ +0.0006  95% CI [+0.0004, +0.0008]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2417 -> model 0.2292   Δ -0.0127  95% CI [-0.0271, +0.0017]  P(better)=0.05  불명확
--- seed 8  (39,812 test rows) ---
  RMSE    naive 0.1390 -> model 0.1389   Δ -0.0001  95% CI [-0.0001, -0.0001]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2658 -> model 0.2685   Δ +0.0026  95% CI [-0.0010, +0.0060]  P(better)=0.93  불명확
--- seed 9  (41,693 test rows) ---
  RMSE    naive 0.1328 -> model 0.1328   Δ -0.0000  95% CI [-0.0000, -0.0000]  P(better)=0.99  유의하게 우세
  drug_r  naive 0.2571 -> model 0.2561   Δ -0.0010  95% CI [-0.0036, +0.0018]  P(better)=0.24  불명확

==============================================================================
LDO — 30개 seed 종합 (각 seed는 다른 split + 다른 초기화)
==============================================================================
  RMSE     Δ 평균 +0.0005  (seed 간 표준편차 0.0015)  모델 우세 16/30 seed  · 1-표본 t 검정 p=0.073
  drug_r   Δ 평균 -0.0108  (seed 간 표준편차 0.0148)  모델 우세 5/30 seed  · 1-표본 t 검정 p=0.000

  seed 내 bootstrap에서 유의: RMSE 10/30 · drug_r 1/30

  판정: 없음 — 차이가 split·초기화 변동 안에 있다.
  (근거: 우세 16/30 · t p=0.073 · 부호검정 p=0.856 · seed 내 유의 10/30)

wrote $DRP_ROOT/results/stepc_GDSC2_nz_LDO_scaffold/bootstrap_LDO.json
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
