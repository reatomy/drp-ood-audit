# Step C vs naive floor — GDSC2_PRISM / LDO

_generated 2026-11-26T17:01:15+09:00 on analysis-server · 30 seeds_

각 seed는 다른 split과 다른 초기화를 쓴다. seed 간 표준편차 안쪽의
차이는 우위가 아니다. 95% 구간이 0을 포함하면 주장하지 않는다.

```
30 seed(s) for LDO: 0, 1, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 2, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 3, 4, 5, 6, 7, 8, 9

--- seed 0  (106,521 test rows) ---
  RMSE    naive 0.9194 -> model 0.9128   Δ -0.0066  95% CI [-0.0072, -0.0061]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2839 -> model 0.2902   Δ +0.0064  95% CI [+0.0005, +0.0127]  P(better)=0.98  유의하게 우세
--- seed 1  (103,614 test rows) ---
  RMSE    naive 0.9065 -> model 0.9052   Δ -0.0012  95% CI [-0.0017, -0.0008]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2997 -> model 0.3005   Δ +0.0008  95% CI [-0.0043, +0.0059]  P(better)=0.61  불명확
--- seed 10  (102,434 test rows) ---
  RMSE    naive 0.9711 -> model 0.9680   Δ -0.0031  95% CI [-0.0038, -0.0025]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.3125 -> model 0.3117   Δ -0.0008  95% CI [-0.0099, +0.0089]  P(better)=0.41  불명확
--- seed 11  (121,690 test rows) ---
  RMSE    naive 0.8836 -> model 0.8857   Δ +0.0021  95% CI [+0.0009, +0.0032]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2881 -> model 0.2766   Δ -0.0114  95% CI [-0.0222, -0.0001]  P(better)=0.02  유의하게 열세
--- seed 12  (120,414 test rows) ---
  RMSE    naive 0.9591 -> model 0.9555   Δ -0.0036  95% CI [-0.0042, -0.0029]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.3056 -> model 0.3085   Δ +0.0030  95% CI [-0.0044, +0.0115]  P(better)=0.77  불명확
--- seed 13  (102,933 test rows) ---
  RMSE    naive 0.9667 -> model 0.9650   Δ -0.0017  95% CI [-0.0024, -0.0010]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2978 -> model 0.3060   Δ +0.0081  95% CI [-0.0011, +0.0180]  P(better)=0.95  불명확
--- seed 14  (93,614 test rows) ---
  RMSE    naive 0.9963 -> model 0.9930   Δ -0.0033  95% CI [-0.0041, -0.0025]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.3008 -> model 0.3074   Δ +0.0066  95% CI [-0.0027, +0.0177]  P(better)=0.91  불명확
--- seed 15  (103,392 test rows) ---
  RMSE    naive 0.9801 -> model 0.9889   Δ +0.0088  95% CI [+0.0067, +0.0109]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2958 -> model 0.2682   Δ -0.0277  95% CI [-0.0442, -0.0103]  P(better)=0.00  유의하게 열세
--- seed 16  (100,315 test rows) ---
  RMSE    naive 0.9290 -> model 0.9257   Δ -0.0033  95% CI [-0.0045, -0.0020]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2777 -> model 0.2712   Δ -0.0068  95% CI [-0.0197, +0.0071]  P(better)=0.15  불명확
--- seed 17  (124,749 test rows) ---
  RMSE    naive 1.1010 -> model 1.1024   Δ +0.0014  95% CI [+0.0003, +0.0024]  P(better)=0.01  유의하게 열세
  drug_r  naive 0.3027 -> model 0.2873   Δ -0.0156  95% CI [-0.0269, -0.0032]  P(better)=0.01  유의하게 열세
--- seed 18  (119,830 test rows) ---
  RMSE    naive 0.9799 -> model 0.9812   Δ +0.0014  95% CI [+0.0003, +0.0024]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2959 -> model 0.2879   Δ -0.0077  95% CI [-0.0187, +0.0039]  P(better)=0.09  불명확
--- seed 19  (116,113 test rows) ---
  RMSE    naive 1.0288 -> model 1.0248   Δ -0.0040  95% CI [-0.0051, -0.0030]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2935 -> model 0.2961   Δ +0.0026  95% CI [-0.0082, +0.0140]  P(better)=0.67  불명확
--- seed 2  (114,779 test rows) ---
  RMSE    naive 1.0636 -> model 1.0647   Δ +0.0011  95% CI [+0.0005, +0.0017]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.3005 -> model 0.2986   Δ -0.0019  95% CI [-0.0066, +0.0029]  P(better)=0.22  불명확
--- seed 20  (125,478 test rows) ---
  RMSE    naive 0.9030 -> model 0.8959   Δ -0.0071  95% CI [-0.0081, -0.0062]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2964 -> model 0.2952   Δ -0.0010  95% CI [-0.0114, +0.0099]  P(better)=0.43  불명확
--- seed 21  (103,183 test rows) ---
  RMSE    naive 0.9781 -> model 0.9746   Δ -0.0035  95% CI [-0.0049, -0.0021]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.3087 -> model 0.2998   Δ -0.0089  95% CI [-0.0227, +0.0048]  P(better)=0.10  불명확
--- seed 22  (110,907 test rows) ---
  RMSE    naive 1.0692 -> model 1.0664   Δ -0.0028  95% CI [-0.0038, -0.0018]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.3013 -> model 0.2965   Δ -0.0049  95% CI [-0.0172, +0.0067]  P(better)=0.21  불명확
--- seed 23  (112,174 test rows) ---
  RMSE    naive 1.0123 -> model 1.0112   Δ -0.0011  95% CI [-0.0018, -0.0005]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2902 -> model 0.2909   Δ +0.0006  95% CI [-0.0062, +0.0083]  P(better)=0.56  불명확
--- seed 24  (117,470 test rows) ---
  RMSE    naive 0.9831 -> model 0.9801   Δ -0.0030  95% CI [-0.0036, -0.0024]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.3066 -> model 0.3080   Δ +0.0014  95% CI [-0.0071, +0.0104]  P(better)=0.62  불명확
--- seed 25  (128,030 test rows) ---
  RMSE    naive 0.9856 -> model 0.9818   Δ -0.0038  95% CI [-0.0047, -0.0029]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2974 -> model 0.3038   Δ +0.0064  95% CI [-0.0015, +0.0149]  P(better)=0.94  불명확
--- seed 26  (91,401 test rows) ---
  RMSE    naive 0.9067 -> model 0.8983   Δ -0.0084  95% CI [-0.0094, -0.0074]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2978 -> model 0.3073   Δ +0.0096  95% CI [-0.0031, +0.0233]  P(better)=0.93  불명확
--- seed 27  (96,182 test rows) ---
  RMSE    naive 1.0813 -> model 1.0790   Δ -0.0024  95% CI [-0.0033, -0.0014]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.3041 -> model 0.2951   Δ -0.0088  95% CI [-0.0218, +0.0043]  P(better)=0.10  불명확
--- seed 28  (98,799 test rows) ---
  RMSE    naive 0.9273 -> model 0.9301   Δ +0.0028  95% CI [+0.0021, +0.0035]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.3118 -> model 0.3041   Δ -0.0076  95% CI [-0.0149, +0.0001]  P(better)=0.03  불명확
--- seed 29  (130,034 test rows) ---
  RMSE    naive 1.0415 -> model 1.0482   Δ +0.0067  95% CI [+0.0059, +0.0076]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2957 -> model 0.2889   Δ -0.0067  95% CI [-0.0169, +0.0034]  P(better)=0.10  불명확
--- seed 3  (101,502 test rows) ---
  RMSE    naive 0.9529 -> model 0.9510   Δ -0.0020  95% CI [-0.0028, -0.0011]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.3035 -> model 0.3096   Δ +0.0061  95% CI [-0.0039, +0.0178]  P(better)=0.86  불명확
--- seed 4  (106,077 test rows) ---
  RMSE    naive 0.9500 -> model 0.9518   Δ +0.0018  95% CI [-0.0001, +0.0037]  P(better)=0.03  불명확
  drug_r  naive 0.2965 -> model 0.2808   Δ -0.0159  95% CI [-0.0333, +0.0001]  P(better)=0.03  불명확
--- seed 5  (109,665 test rows) ---
  RMSE    naive 1.0371 -> model 1.0360   Δ -0.0012  95% CI [-0.0021, -0.0004]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2915 -> model 0.2984   Δ +0.0069  95% CI [-0.0037, +0.0178]  P(better)=0.90  불명확
--- seed 6  (127,302 test rows) ---
  RMSE    naive 0.9330 -> model 0.9324   Δ -0.0006  95% CI [-0.0017, +0.0004]  P(better)=0.89  불명확
  drug_r  naive 0.2911 -> model 0.2753   Δ -0.0158  95% CI [-0.0255, -0.0058]  P(better)=0.00  유의하게 열세
--- seed 7  (122,018 test rows) ---
  RMSE    naive 0.9698 -> model 0.9692   Δ -0.0006  95% CI [-0.0012, +0.0001]  P(better)=0.94  불명확
  drug_r  naive 0.2875 -> model 0.2933   Δ +0.0058  95% CI [-0.0015, +0.0136]  P(better)=0.95  불명확
--- seed 8  (102,079 test rows) ---
  RMSE    naive 1.0442 -> model 1.0430   Δ -0.0012  95% CI [-0.0017, -0.0007]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.3090 -> model 0.3117   Δ +0.0027  95% CI [-0.0018, +0.0070]  P(better)=0.89  불명확
--- seed 9  (102,626 test rows) ---
  RMSE    naive 0.9584 -> model 0.9573   Δ -0.0012  95% CI [-0.0018, -0.0005]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.3083 -> model 0.3099   Δ +0.0017  95% CI [-0.0046, +0.0087]  P(better)=0.68  불명확

==============================================================================
LDO — 30개 seed 종합 (각 seed는 다른 split + 다른 초기화)
==============================================================================
  RMSE     Δ 평균 -0.0013  (seed 간 표준편차 0.0036)  모델 우세 22/30 seed  · 1-표본 t 검정 p=0.055
  drug_r   Δ 평균 -0.0024  (seed 간 표준편차 0.0089)  모델 우세 15/30 seed  · 1-표본 t 검정 p=0.145

  seed 내 bootstrap에서 유의: RMSE 20/30 · drug_r 1/30

  판정: 징후 있으나 불충분 — 22/30 seed 에서 우세하지만 seed 간 검정이 유의하지 않다 (t p=0.055, 부호검정 p=0.016). 우위를 주장하지 말 것.
  (근거: 우세 22/30 · t p=0.055 · 부호검정 p=0.016 · seed 내 유의 20/30)

wrote $DRP_ROOT/results/stepc_GDSC2_PRISM_LDO/bootstrap_LDO.json
```

## 입력
```json
{
  "out_name": "GDSC2_PRISM",
  "label": "AUC",
  "label_norm": "zscore",
  "drug_features": "morgan2048",
  "gene_list": "landmark_genes_reduced",
  "n_pairs": 554588,
  "n_cells": 954,
  "n_drugs": 1377,
  "cell_dim": 270,
  "drug_dim": 2048,
  "smiles_coverage": "1377/1377",
  "smiles_comma_cleaned": 635,
  "per_dataset": {
    "GDSC2": {
      "pairs": 199791,
      "drugs": 247,
      "cells": 941
    },
    "PRISM": {
      "pairs": 354797,
      "drugs": 1130,
      "cells": 350
    }
  },
  "drugs_dropped_as_duplicate": 106,
  "drugs_dropped_no_smiles": 40
}```
