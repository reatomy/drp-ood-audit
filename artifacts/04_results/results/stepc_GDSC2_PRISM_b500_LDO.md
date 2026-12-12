# Step C vs naive floor — GDSC2_PRISM_b500 / LDO

_generated 2026-12-03T16:42:35+09:00 on analysis-server · 30 seeds_

각 seed는 다른 split과 다른 초기화를 쓴다. seed 간 표준편차 안쪽의
차이는 우위가 아니다. 95% 구간이 0을 포함하면 주장하지 않는다.

```
30 seed(s) for LDO: 0, 1, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 2, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 3, 4, 5, 6, 7, 8, 9

--- seed 0  (62,204 test rows) ---
  RMSE    naive 0.9270 -> model 0.9115   Δ -0.0155  95% CI [-0.0174, -0.0135]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2634 -> model 0.2616   Δ -0.0019  95% CI [-0.0312, +0.0249]  P(better)=0.45  불명확
--- seed 1  (49,783 test rows) ---
  RMSE    naive 1.0812 -> model 1.0869   Δ +0.0057  95% CI [+0.0044, +0.0070]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2641 -> model 0.2471   Δ -0.0166  95% CI [-0.0418, +0.0088]  P(better)=0.10  불명확
--- seed 10  (64,558 test rows) ---
  RMSE    naive 0.8312 -> model 0.8261   Δ -0.0051  95% CI [-0.0072, -0.0031]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2227 -> model 0.2346   Δ +0.0118  95% CI [-0.0085, +0.0343]  P(better)=0.87  불명확
--- seed 11  (46,690 test rows) ---
  RMSE    naive 0.8990 -> model 0.8910   Δ -0.0080  95% CI [-0.0094, -0.0066]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2068 -> model 0.2059   Δ -0.0009  95% CI [-0.0229, +0.0239]  P(better)=0.46  불명확
--- seed 12  (51,919 test rows) ---
  RMSE    naive 0.9461 -> model 0.9435   Δ -0.0027  95% CI [-0.0042, -0.0012]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2401 -> model 0.2368   Δ -0.0029  95% CI [-0.0223, +0.0187]  P(better)=0.37  불명확
--- seed 13  (58,412 test rows) ---
  RMSE    naive 0.9499 -> model 0.9657   Δ +0.0157  95% CI [+0.0129, +0.0187]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2489 -> model 0.2056   Δ -0.0437  95% CI [-0.0733, -0.0108]  P(better)=0.01  유의하게 열세
--- seed 14  (66,190 test rows) ---
  RMSE    naive 0.9695 -> model 0.9957   Δ +0.0262  95% CI [+0.0232, +0.0291]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2381 -> model 0.1938   Δ -0.0441  95% CI [-0.0756, -0.0140]  P(better)=0.00  유의하게 열세
--- seed 15  (53,753 test rows) ---
  RMSE    naive 0.8405 -> model 0.8181   Δ -0.0223  95% CI [-0.0241, -0.0205]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2362 -> model 0.2568   Δ +0.0205  95% CI [-0.0062, +0.0487]  P(better)=0.94  불명확
--- seed 16  (59,818 test rows) ---
  RMSE    naive 1.1326 -> model 1.1370   Δ +0.0044  95% CI [+0.0022, +0.0065]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2533 -> model 0.2214   Δ -0.0320  95% CI [-0.0658, +0.0004]  P(better)=0.03  불명확
--- seed 17  (62,112 test rows) ---
  RMSE    naive 0.9650 -> model 0.9681   Δ +0.0032  95% CI [+0.0021, +0.0043]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2247 -> model 0.2158   Δ -0.0089  95% CI [-0.0268, +0.0106]  P(better)=0.17  불명확
--- seed 18  (57,870 test rows) ---
  RMSE    naive 1.0182 -> model 1.0125   Δ -0.0057  95% CI [-0.0074, -0.0040]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2850 -> model 0.2740   Δ -0.0108  95% CI [-0.0309, +0.0093]  P(better)=0.15  불명확
--- seed 19  (47,512 test rows) ---
  RMSE    naive 0.9916 -> model 0.9806   Δ -0.0110  95% CI [-0.0132, -0.0088]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2328 -> model 0.2542   Δ +0.0218  95% CI [-0.0050, +0.0522]  P(better)=0.94  불명확
--- seed 2  (56,052 test rows) ---
  RMSE    naive 0.9337 -> model 0.9319   Δ -0.0019  95% CI [-0.0028, -0.0009]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2401 -> model 0.2289   Δ -0.0113  95% CI [-0.0220, -0.0006]  P(better)=0.02  유의하게 열세
--- seed 20  (52,460 test rows) ---
  RMSE    naive 0.9054 -> model 0.9066   Δ +0.0012  95% CI [+0.0006, +0.0017]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2337 -> model 0.2375   Δ +0.0038  95% CI [-0.0043, +0.0128]  P(better)=0.81  불명확
--- seed 21  (45,580 test rows) ---
  RMSE    naive 0.9130 -> model 0.9091   Δ -0.0039  95% CI [-0.0052, -0.0026]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2457 -> model 0.2458   Δ +0.0002  95% CI [-0.0217, +0.0242]  P(better)=0.50  불명확
--- seed 22  (56,403 test rows) ---
  RMSE    naive 0.9433 -> model 0.9425   Δ -0.0008  95% CI [-0.0026, +0.0009]  P(better)=0.82  불명확
  drug_r  naive 0.2764 -> model 0.2730   Δ -0.0033  95% CI [-0.0268, +0.0200]  P(better)=0.38  불명확
--- seed 23  (52,922 test rows) ---
  RMSE    naive 1.1051 -> model 1.1046   Δ -0.0005  95% CI [-0.0011, +0.0001]  P(better)=0.94  불명확
  drug_r  naive 0.2434 -> model 0.2386   Δ -0.0049  95% CI [-0.0143, +0.0049]  P(better)=0.17  불명확
--- seed 24  (54,871 test rows) ---
  RMSE    naive 1.0754 -> model 1.0715   Δ -0.0038  95% CI [-0.0047, -0.0030]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2556 -> model 0.2463   Δ -0.0092  95% CI [-0.0198, +0.0011]  P(better)=0.03  불명확
--- seed 25  (59,603 test rows) ---
  RMSE    naive 0.8687 -> model 0.8682   Δ -0.0005  95% CI [-0.0027, +0.0016]  P(better)=0.66  불명확
  drug_r  naive 0.2434 -> model 0.2535   Δ +0.0106  95% CI [-0.0131, +0.0318]  P(better)=0.83  불명확
--- seed 26  (53,911 test rows) ---
  RMSE    naive 0.9129 -> model 0.9161   Δ +0.0032  95% CI [+0.0026, +0.0039]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2378 -> model 0.2338   Δ -0.0039  95% CI [-0.0173, +0.0095]  P(better)=0.29  불명확
--- seed 27  (55,804 test rows) ---
  RMSE    naive 1.1858 -> model 1.1738   Δ -0.0120  95% CI [-0.0130, -0.0110]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2681 -> model 0.2721   Δ +0.0040  95% CI [-0.0041, +0.0122]  P(better)=0.83  불명확
--- seed 28  (53,434 test rows) ---
  RMSE    naive 0.9566 -> model 0.9562   Δ -0.0004  95% CI [-0.0020, +0.0012]  P(better)=0.71  불명확
  drug_r  naive 0.2540 -> model 0.2377   Δ -0.0161  95% CI [-0.0323, +0.0027]  P(better)=0.04  불명확
--- seed 29  (52,485 test rows) ---
  RMSE    naive 1.1601 -> model 1.1586   Δ -0.0016  95% CI [-0.0033, +0.0002]  P(better)=0.97  불명확
  drug_r  naive 0.2576 -> model 0.2556   Δ -0.0019  95% CI [-0.0286, +0.0264]  P(better)=0.44  불명확
--- seed 3  (55,334 test rows) ---
  RMSE    naive 1.0019 -> model 1.0121   Δ +0.0101  95% CI [+0.0081, +0.0123]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2623 -> model 0.2534   Δ -0.0095  95% CI [-0.0354, +0.0180]  P(better)=0.23  불명확
--- seed 4  (53,239 test rows) ---
  RMSE    naive 0.8895 -> model 0.8947   Δ +0.0052  95% CI [+0.0040, +0.0064]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2335 -> model 0.2263   Δ -0.0073  95% CI [-0.0290, +0.0143]  P(better)=0.25  불명확
--- seed 5  (52,442 test rows) ---
  RMSE    naive 0.9865 -> model 0.9784   Δ -0.0081  95% CI [-0.0104, -0.0059]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2921 -> model 0.2525   Δ -0.0395  95% CI [-0.0707, -0.0085]  P(better)=0.01  유의하게 열세
--- seed 6  (59,167 test rows) ---
  RMSE    naive 1.1100 -> model 1.1083   Δ -0.0017  95% CI [-0.0028, -0.0007]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2491 -> model 0.2466   Δ -0.0025  95% CI [-0.0196, +0.0151]  P(better)=0.38  불명확
--- seed 7  (61,849 test rows) ---
  RMSE    naive 0.9443 -> model 0.9446   Δ +0.0004  95% CI [-0.0019, +0.0026]  P(better)=0.37  불명확
  drug_r  naive 0.2671 -> model 0.2380   Δ -0.0287  95% CI [-0.0576, +0.0014]  P(better)=0.03  불명확
--- seed 8  (59,948 test rows) ---
  RMSE    naive 0.9428 -> model 0.9319   Δ -0.0109  95% CI [-0.0134, -0.0086]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2499 -> model 0.2557   Δ +0.0056  95% CI [-0.0142, +0.0274]  P(better)=0.71  불명확
--- seed 9  (48,969 test rows) ---
  RMSE    naive 1.1261 -> model 1.1225   Δ -0.0036  95% CI [-0.0059, -0.0011]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2118 -> model 0.2007   Δ -0.0110  95% CI [-0.0498, +0.0280]  P(better)=0.29  불명확

==============================================================================
LDO — 30개 seed 종합 (각 seed는 다른 split + 다른 초기화)
==============================================================================
  RMSE     Δ 평균 -0.0015  (seed 간 표준편차 0.0092)  모델 우세 20/30 seed  · 1-표본 t 검정 p=0.380
  drug_r   Δ 평균 -0.0078  (seed 간 표준편차 0.0165)  모델 우세 8/30 seed  · 1-표본 t 검정 p=0.015

  seed 내 bootstrap에서 유의: RMSE 15/30 · drug_r 0/30

  판정: 없음 — 차이가 split·초기화 변동 안에 있다.
  (근거: 우세 20/30 · t p=0.380 · 부호검정 p=0.099 · seed 내 유의 15/30)

wrote $DRP_ROOT/results/stepc_GDSC2_PRISM_b500_LDO/bootstrap_LDO.json
```

## 입력
```json
{
  "out_name": "GDSC2_PRISM_b500",
  "label": "AUC",
  "label_norm": "zscore",
  "drug_features": "morgan2048",
  "gene_list": "landmark_genes_reduced",
  "n_pairs": 279709,
  "n_cells": 954,
  "n_drugs": 500,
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
  "drugs_dropped_no_smiles": 40,
  "subsampled_from": "GDSC2_PRISM",
  "subsample_seed": 0,
  "subsample_keep_source": "GDSC2",
  "subsample_only_kept": false,
  "subsample_target_drugs": 500,
  "subsample_source_counts": {
    "GDSC2": 199791,
    "PRISM": 79918
  }
}```
