# Step C vs naive floor — GDSC2_PRISM_b247 / LDO

_generated 2026-12-03T16:56:12+09:00 on analysis-server · 30 seeds_

각 seed는 다른 split과 다른 초기화를 쓴다. seed 간 표준편차 안쪽의
차이는 우위가 아니다. 95% 구간이 0을 포함하면 주장하지 않는다.

```
30 seed(s) for LDO: 0, 1, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 2, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 3, 4, 5, 6, 7, 8, 9

--- seed 0  (39,259 test rows) ---
  RMSE    naive 0.9072 -> model 0.9410   Δ +0.0339  95% CI [+0.0296, +0.0381]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2574 -> model 0.1927   Δ -0.0644  95% CI [-0.1189, -0.0146]  P(better)=0.01  유의하게 열세
--- seed 1  (42,889 test rows) ---
  RMSE    naive 0.9832 -> model 0.9787   Δ -0.0044  95% CI [-0.0077, -0.0013]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2754 -> model 0.2931   Δ +0.0186  95% CI [-0.0367, +0.0749]  P(better)=0.74  불명확
--- seed 10  (40,819 test rows) ---
  RMSE    naive 0.9074 -> model 0.9060   Δ -0.0014  95% CI [-0.0049, +0.0022]  P(better)=0.77  불명확
  drug_r  naive 0.2621 -> model 0.2606   Δ -0.0027  95% CI [-0.0602, +0.0552]  P(better)=0.46  불명확
--- seed 11  (40,211 test rows) ---
  RMSE    naive 0.7815 -> model 0.7780   Δ -0.0035  95% CI [-0.0064, -0.0006]  P(better)=0.99  유의하게 우세
  drug_r  naive 0.2768 -> model 0.2777   Δ +0.0004  95% CI [-0.0430, +0.0415]  P(better)=0.52  불명확
--- seed 12  (39,314 test rows) ---
  RMSE    naive 1.2363 -> model 1.2360   Δ -0.0004  95% CI [-0.0007, -0.0000]  P(better)=0.99  유의하게 우세
  drug_r  naive 0.2518 -> model 0.2482   Δ -0.0036  95% CI [-0.0116, +0.0039]  P(better)=0.17  불명확
--- seed 13  (39,219 test rows) ---
  RMSE    naive 1.0918 -> model 1.0758   Δ -0.0160  95% CI [-0.0194, -0.0125]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.3190 -> model 0.3365   Δ +0.0177  95% CI [-0.0284, +0.0689]  P(better)=0.77  불명확
--- seed 14  (39,126 test rows) ---
  RMSE    naive 0.8661 -> model 0.8673   Δ +0.0012  95% CI [-0.0012, +0.0039]  P(better)=0.18  불명확
  drug_r  naive 0.2558 -> model 0.2433   Δ -0.0133  95% CI [-0.0609, +0.0368]  P(better)=0.30  불명확
--- seed 15  (39,638 test rows) ---
  RMSE    naive 0.9433 -> model 0.9520   Δ +0.0087  95% CI [+0.0059, +0.0115]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2754 -> model 0.2153   Δ -0.0597  95% CI [-0.1107, -0.0147]  P(better)=0.00  유의하게 열세
--- seed 16  (38,193 test rows) ---
  RMSE    naive 0.9348 -> model 0.9291   Δ -0.0057  95% CI [-0.0089, -0.0026]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2296 -> model 0.2259   Δ -0.0033  95% CI [-0.0576, +0.0504]  P(better)=0.46  불명확
--- seed 17  (43,401 test rows) ---
  RMSE    naive 0.9502 -> model 0.9712   Δ +0.0210  95% CI [+0.0174, +0.0246]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2341 -> model 0.2059   Δ -0.0293  95% CI [-0.0933, +0.0333]  P(better)=0.17  불명확
--- seed 18  (37,671 test rows) ---
  RMSE    naive 0.9486 -> model 0.9653   Δ +0.0167  95% CI [+0.0134, +0.0199]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2104 -> model 0.1944   Δ -0.0155  95% CI [-0.0763, +0.0458]  P(better)=0.31  불명확
--- seed 19  (38,013 test rows) ---
  RMSE    naive 0.8815 -> model 0.8825   Δ +0.0010  95% CI [+0.0006, +0.0013]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2412 -> model 0.2428   Δ +0.0016  95% CI [-0.0056, +0.0090]  P(better)=0.66  불명확
--- seed 2  (39,040 test rows) ---
  RMSE    naive 0.9196 -> model 0.9080   Δ -0.0116  95% CI [-0.0136, -0.0098]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2464 -> model 0.2516   Δ +0.0052  95% CI [-0.0229, +0.0350]  P(better)=0.63  불명확
--- seed 20  (38,885 test rows) ---
  RMSE    naive 0.8457 -> model 0.8366   Δ -0.0091  95% CI [-0.0135, -0.0047]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2577 -> model 0.2415   Δ -0.0163  95% CI [-0.0858, +0.0551]  P(better)=0.31  불명확
--- seed 21  (40,131 test rows) ---
  RMSE    naive 0.9616 -> model 0.9548   Δ -0.0067  95% CI [-0.0106, -0.0030]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2432 -> model 0.2230   Δ -0.0197  95% CI [-0.0884, +0.0554]  P(better)=0.30  불명확
--- seed 22  (38,118 test rows) ---
  RMSE    naive 0.8656 -> model 0.8634   Δ -0.0023  95% CI [-0.0057, +0.0012]  P(better)=0.89  불명확
  drug_r  naive 0.2465 -> model 0.2366   Δ -0.0095  95% CI [-0.0587, +0.0384]  P(better)=0.36  불명확
--- seed 23  (40,183 test rows) ---
  RMSE    naive 0.8672 -> model 0.8562   Δ -0.0110  95% CI [-0.0141, -0.0080]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2259 -> model 0.2296   Δ +0.0040  95% CI [-0.0371, +0.0442]  P(better)=0.59  불명확
--- seed 24  (43,304 test rows) ---
  RMSE    naive 1.0325 -> model 1.0341   Δ +0.0017  95% CI [-0.0027, +0.0060]  P(better)=0.22  불명확
  drug_r  naive 0.2756 -> model 0.2688   Δ -0.0062  95% CI [-0.0547, +0.0413]  P(better)=0.41  불명확
--- seed 25  (39,363 test rows) ---
  RMSE    naive 0.9001 -> model 0.9037   Δ +0.0036  95% CI [-0.0005, +0.0078]  P(better)=0.04  불명확
  drug_r  naive 0.2271 -> model 0.2664   Δ +0.0393  95% CI [-0.0367, +0.1153]  P(better)=0.84  불명확
--- seed 26  (43,155 test rows) ---
  RMSE    naive 1.1547 -> model 1.1737   Δ +0.0190  95% CI [+0.0161, +0.0219]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2531 -> model 0.2462   Δ -0.0065  95% CI [-0.0474, +0.0361]  P(better)=0.37  불명확
--- seed 27  (46,524 test rows) ---
  RMSE    naive 0.8515 -> model 0.8626   Δ +0.0111  95% CI [+0.0074, +0.0147]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2630 -> model 0.2558   Δ -0.0064  95% CI [-0.0627, +0.0520]  P(better)=0.41  불명확
--- seed 28  (38,101 test rows) ---
  RMSE    naive 0.9359 -> model 0.9495   Δ +0.0136  95% CI [+0.0089, +0.0182]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.1821 -> model 0.1920   Δ +0.0099  95% CI [-0.0633, +0.0793]  P(better)=0.61  불명확
--- seed 29  (41,165 test rows) ---
  RMSE    naive 0.9263 -> model 0.9223   Δ -0.0040  95% CI [-0.0044, -0.0035]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.1853 -> model 0.1937   Δ +0.0085  95% CI [-0.0000, +0.0175]  P(better)=0.97  불명확
--- seed 3  (38,345 test rows) ---
  RMSE    naive 1.0222 -> model 1.0195   Δ -0.0027  95% CI [-0.0058, +0.0003]  P(better)=0.96  불명확
  drug_r  naive 0.2525 -> model 0.2697   Δ +0.0173  95% CI [-0.0354, +0.0733]  P(better)=0.73  불명확
--- seed 4  (41,640 test rows) ---
  RMSE    naive 0.9185 -> model 0.9255   Δ +0.0071  95% CI [+0.0028, +0.0114]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2738 -> model 0.2047   Δ -0.0702  95% CI [-0.1493, +0.0114]  P(better)=0.04  불명확
--- seed 5  (42,485 test rows) ---
  RMSE    naive 0.9633 -> model 0.9657   Δ +0.0024  95% CI [+0.0004, +0.0046]  P(better)=0.01  유의하게 열세
  drug_r  naive 0.2294 -> model 0.2143   Δ -0.0154  95% CI [-0.0534, +0.0215]  P(better)=0.22  불명확
--- seed 6  (43,593 test rows) ---
  RMSE    naive 0.8904 -> model 0.8927   Δ +0.0023  95% CI [+0.0020, +0.0027]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.2387 -> model 0.2327   Δ -0.0059  95% CI [-0.0119, -0.0003]  P(better)=0.02  유의하게 열세
--- seed 7  (40,483 test rows) ---
  RMSE    naive 0.9718 -> model 0.9711   Δ -0.0007  95% CI [-0.0012, -0.0002]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2531 -> model 0.2616   Δ +0.0085  95% CI [-0.0012, +0.0193]  P(better)=0.95  불명확
--- seed 8  (40,013 test rows) ---
  RMSE    naive 0.9093 -> model 0.8967   Δ -0.0126  95% CI [-0.0146, -0.0106]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2653 -> model 0.2808   Δ +0.0155  95% CI [-0.0155, +0.0483]  P(better)=0.83  불명확
--- seed 9  (42,033 test rows) ---
  RMSE    naive 0.8970 -> model 0.8939   Δ -0.0031  95% CI [-0.0052, -0.0011]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2407 -> model 0.2349   Δ -0.0055  95% CI [-0.0376, +0.0291]  P(better)=0.37  불명확

==============================================================================
LDO — 30개 seed 종합 (각 seed는 다른 split + 다른 초기화)
==============================================================================
  RMSE     Δ 평균 +0.0016  (seed 간 표준편차 0.0110)  모델 우세 16/30 seed  · 1-표본 t 검정 p=0.436
  drug_r   Δ 평균 -0.0069  (seed 간 표준편차 0.0239)  모델 우세 12/30 seed  · 1-표본 t 검정 p=0.123

  seed 내 bootstrap에서 유의: RMSE 13/30 · drug_r 0/30

  판정: 없음 — 차이가 split·초기화 변동 안에 있다.
  (근거: 우세 16/30 · t p=0.436 · 부호검정 p=0.856 · seed 내 유의 13/30)

wrote $DRP_ROOT/results/stepc_GDSC2_PRISM_b247_LDO/bootstrap_LDO.json
```

## 입력
```json
{
  "out_name": "GDSC2_PRISM_b247",
  "label": "AUC",
  "label_norm": "zscore",
  "drug_features": "morgan2048",
  "gene_list": "landmark_genes_reduced",
  "n_pairs": 199791,
  "n_cells": 954,
  "n_drugs": 247,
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
  "subsample_only_kept": true,
  "subsample_target_drugs": null,
  "subsample_source_counts": {
    "GDSC2": 199791
  }
}```
