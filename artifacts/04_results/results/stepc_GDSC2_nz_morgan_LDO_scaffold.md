# Step C vs naive floor — GDSC2_nz_morgan / LDO

_generated 2026-12-03T17:23:24+09:00 on analysis-server · 30 seeds_

각 seed는 다른 split과 다른 초기화를 쓴다. seed 간 표준편차 안쪽의
차이는 우위가 아니다. 95% 구간이 0을 포함하면 주장하지 않는다.

```
30 seed(s) for LDO: 0, 1, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 2, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 3, 4, 5, 6, 7, 8, 9

--- seed 0  (40,958 test rows) ---
  RMSE    naive 0.1376 -> model 0.1395   Δ +0.0019  95% CI [+0.0013, +0.0026]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2803 -> model 0.2290   Δ -0.0520  95% CI [-0.0999, -0.0067]  P(better)=0.01  유의하게 열세
--- seed 1  (40,533 test rows) ---
  RMSE    naive 0.1596 -> model 0.1585   Δ -0.0011  95% CI [-0.0018, -0.0004]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.3136 -> model 0.2877   Δ -0.0243  95% CI [-0.0988, +0.0511]  P(better)=0.27  불명확
--- seed 10  (39,252 test rows) ---
  RMSE    naive 0.1368 -> model 0.1353   Δ -0.0015  95% CI [-0.0022, -0.0008]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2607 -> model 0.3074   Δ +0.0471  95% CI [-0.0022, +0.0995]  P(better)=0.97  불명확
--- seed 11  (40,233 test rows) ---
  RMSE    naive 0.1180 -> model 0.1174   Δ -0.0006  95% CI [-0.0008, -0.0004]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2913 -> model 0.2829   Δ -0.0091  95% CI [-0.0438, +0.0252]  P(better)=0.29  불명확
--- seed 12  (39,191 test rows) ---
  RMSE    naive 0.1852 -> model 0.1831   Δ -0.0022  95% CI [-0.0025, -0.0018]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.1898 -> model 0.2201   Δ +0.0309  95% CI [-0.0082, +0.0748]  P(better)=0.93  불명확
--- seed 13  (39,956 test rows) ---
  RMSE    naive 0.1604 -> model 0.1560   Δ -0.0044  95% CI [-0.0050, -0.0039]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.3110 -> model 0.3323   Δ +0.0213  95% CI [-0.0282, +0.0729]  P(better)=0.80  불명확
--- seed 14  (38,270 test rows) ---
  RMSE    naive 0.1307 -> model 0.1376   Δ +0.0069  95% CI [+0.0061, +0.0077]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2693 -> model 0.2123   Δ -0.0563  95% CI [-0.1148, +0.0015]  P(better)=0.03  불명확
--- seed 15  (39,853 test rows) ---
  RMSE    naive 0.1432 -> model 0.1461   Δ +0.0029  95% CI [+0.0023, +0.0036]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2748 -> model 0.2012   Δ -0.0733  95% CI [-0.1237, -0.0229]  P(better)=0.00  유의하게 열세
--- seed 16  (37,967 test rows) ---
  RMSE    naive 0.1426 -> model 0.1431   Δ +0.0005  95% CI [-0.0000, +0.0010]  P(better)=0.04  불명확
  drug_r  naive 0.2303 -> model 0.2177   Δ -0.0124  95% CI [-0.0726, +0.0503]  P(better)=0.34  불명확
--- seed 17  (43,194 test rows) ---
  RMSE    naive 0.1435 -> model 0.1472   Δ +0.0037  95% CI [+0.0031, +0.0043]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2368 -> model 0.1906   Δ -0.0472  95% CI [-0.1184, +0.0238]  P(better)=0.09  불명확
--- seed 18  (37,671 test rows) ---
  RMSE    naive 0.1438 -> model 0.1448   Δ +0.0010  95% CI [+0.0008, +0.0013]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2239 -> model 0.1868   Δ -0.0367  95% CI [-0.0787, +0.0039]  P(better)=0.04  불명확
--- seed 19  (37,984 test rows) ---
  RMSE    naive 0.1362 -> model 0.1376   Δ +0.0014  95% CI [+0.0012, +0.0016]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2061 -> model 0.1834   Δ -0.0228  95% CI [-0.0586, +0.0123]  P(better)=0.11  불명확
--- seed 2  (36,927 test rows) ---
  RMSE    naive 0.1370 -> model 0.1360   Δ -0.0009  95% CI [-0.0014, -0.0005]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2302 -> model 0.2359   Δ +0.0063  95% CI [-0.0191, +0.0333]  P(better)=0.66  불명확
--- seed 20  (40,123 test rows) ---
  RMSE    naive 0.1383 -> model 0.1377   Δ -0.0006  95% CI [-0.0013, +0.0001]  P(better)=0.97  불명확
  drug_r  naive 0.2310 -> model 0.2300   Δ -0.0004  95% CI [-0.0611, +0.0617]  P(better)=0.49  불명확
--- seed 21  (40,187 test rows) ---
  RMSE    naive 0.1446 -> model 0.1442   Δ -0.0004  95% CI [-0.0007, -0.0002]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2498 -> model 0.2512   Δ +0.0007  95% CI [-0.0336, +0.0349]  P(better)=0.51  불명확
--- seed 22  (40,297 test rows) ---
  RMSE    naive 0.1388 -> model 0.1397   Δ +0.0009  95% CI [+0.0006, +0.0012]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2398 -> model 0.2405   Δ +0.0017  95% CI [-0.0390, +0.0458]  P(better)=0.52  불명확
--- seed 23  (40,158 test rows) ---
  RMSE    naive 0.1320 -> model 0.1302   Δ -0.0018  95% CI [-0.0021, -0.0015]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2052 -> model 0.2065   Δ +0.0011  95% CI [-0.0372, +0.0374]  P(better)=0.53  불명확
--- seed 24  (40,746 test rows) ---
  RMSE    naive 0.1409 -> model 0.1384   Δ -0.0025  95% CI [-0.0030, -0.0020]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2567 -> model 0.2768   Δ +0.0207  95% CI [-0.0366, +0.0788]  P(better)=0.75  불명확
--- seed 25  (39,596 test rows) ---
  RMSE    naive 0.1359 -> model 0.1386   Δ +0.0027  95% CI [+0.0021, +0.0034]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2218 -> model 0.2290   Δ +0.0078  95% CI [-0.0617, +0.0701]  P(better)=0.60  불명확
--- seed 26  (43,482 test rows) ---
  RMSE    naive 0.1812 -> model 0.1811   Δ -0.0001  95% CI [-0.0005, +0.0004]  P(better)=0.62  불명확
  drug_r  naive 0.2839 -> model 0.2738   Δ -0.0095  95% CI [-0.0430, +0.0225]  P(better)=0.29  불명확
--- seed 27  (46,372 test rows) ---
  RMSE    naive 0.1398 -> model 0.1420   Δ +0.0022  95% CI [+0.0019, +0.0026]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2705 -> model 0.2525   Δ -0.0179  95% CI [-0.0643, +0.0244]  P(better)=0.21  불명확
--- seed 28  (38,172 test rows) ---
  RMSE    naive 0.1412 -> model 0.1431   Δ +0.0019  95% CI [+0.0012, +0.0026]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.1832 -> model 0.1983   Δ +0.0152  95% CI [-0.0598, +0.0876]  P(better)=0.66  불명확
--- seed 29  (41,961 test rows) ---
  RMSE    naive 0.1423 -> model 0.1396   Δ -0.0026  95% CI [-0.0032, -0.0021]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.1803 -> model 0.1892   Δ +0.0086  95% CI [-0.0327, +0.0484]  P(better)=0.67  불명확
--- seed 3  (41,154 test rows) ---
  RMSE    naive 0.1507 -> model 0.1496   Δ -0.0010  95% CI [-0.0015, -0.0006]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2723 -> model 0.2621   Δ -0.0112  95% CI [-0.0575, +0.0382]  P(better)=0.33  불명확
--- seed 4  (40,898 test rows) ---
  RMSE    naive 0.1443 -> model 0.1432   Δ -0.0011  95% CI [-0.0016, -0.0006]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2737 -> model 0.2552   Δ -0.0190  95% CI [-0.0842, +0.0450]  P(better)=0.29  불명확
--- seed 5  (42,485 test rows) ---
  RMSE    naive 0.1466 -> model 0.1477   Δ +0.0012  95% CI [+0.0007, +0.0017]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2292 -> model 0.2094   Δ -0.0208  95% CI [-0.0753, +0.0319]  P(better)=0.22  불명확
--- seed 6  (39,356 test rows) ---
  RMSE    naive 0.1481 -> model 0.1492   Δ +0.0011  95% CI [+0.0008, +0.0015]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2564 -> model 0.2169   Δ -0.0395  95% CI [-0.0754, -0.0047]  P(better)=0.02  유의하게 열세
--- seed 7  (39,134 test rows) ---
  RMSE    naive 0.1363 -> model 0.1367   Δ +0.0003  95% CI [+0.0000, +0.0006]  P(better)=0.01  유의하게 열세
  drug_r  naive 0.2417 -> model 0.2113   Δ -0.0306  95% CI [-0.0805, +0.0162]  P(better)=0.09  불명확
--- seed 8  (39,812 test rows) ---
  RMSE    naive 0.1390 -> model 0.1369   Δ -0.0022  95% CI [-0.0025, -0.0018]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2658 -> model 0.2865   Δ +0.0207  95% CI [-0.0138, +0.0580]  P(better)=0.87  불명확
--- seed 9  (41,693 test rows) ---
  RMSE    naive 0.1328 -> model 0.1328   Δ +0.0001  95% CI [-0.0002, +0.0003]  P(better)=0.32  불명확
  drug_r  naive 0.2571 -> model 0.2546   Δ -0.0023  95% CI [-0.0265, +0.0215]  P(better)=0.42  불명확

==============================================================================
LDO — 30개 seed 종합 (각 seed는 다른 split + 다른 초기화)
==============================================================================
  RMSE     Δ 평균 +0.0002  (seed 간 표준편차 0.0023)  모델 우세 15/30 seed  · 1-표본 t 검정 p=0.648
  drug_r   Δ 평균 -0.0102  (seed 간 표준편차 0.0273)  모델 우세 12/30 seed  · 1-표본 t 검정 p=0.050

  seed 내 bootstrap에서 유의: RMSE 13/30 · drug_r 0/30

  판정: 없음 — 차이가 split·초기화 변동 안에 있다.
  (근거: 우세 15/30 · t p=0.648 · 부호검정 p=1.000 · seed 내 유의 13/30)

wrote $DRP_ROOT/results/stepc_GDSC2_nz_morgan_LDO_scaffold/bootstrap_LDO.json
```

## 입력
```json
{
  "dataset": "GDSC2",
  "out_name": "GDSC2_nz_morgan",
  "label": "AUC_curvecurator",
  "drug_features": "morgan",
  "gene_list": "landmark_genes_reduced",
  "add_omics": [],
  "standardized": true,
  "n_pairs": 199053,
  "n_cells": 1010,
  "n_drugs": 246,
  "cell_dim": 270,
  "drug_dim": 2048,
  "smiles_coverage": "246/246",
  "featureless_drugs": 41,
  "featureless_dropped": true
}```
