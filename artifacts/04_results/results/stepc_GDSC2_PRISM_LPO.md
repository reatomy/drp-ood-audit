# Step C vs naive floor — GDSC2_PRISM / LPO

_generated 2026-11-30T18:55:25+09:00 on analysis-server · 30 seeds_

각 seed는 다른 split과 다른 초기화를 쓴다. seed 간 표준편차 안쪽의
차이는 우위가 아니다. 95% 구간이 0을 포함하면 주장하지 않는다.

```
30 seed(s) for LPO: 0, 1, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 2, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 3, 4, 5, 6, 7, 8, 9

--- seed 0  (110,918 test rows) ---
  RMSE    naive 0.6376 -> model 0.5755   Δ -0.0621  95% CI [-0.0662, -0.0581]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2983 -> model 0.4035   Δ +0.1052  95% CI [+0.0947, +0.1157]  P(better)=1.00  유의하게 우세
--- seed 1  (110,918 test rows) ---
  RMSE    naive 0.6380 -> model 0.5709   Δ -0.0671  95% CI [-0.0709, -0.0632]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2952 -> model 0.4005   Δ +0.1053  95% CI [+0.0945, +0.1160]  P(better)=1.00  유의하게 우세
--- seed 10  (110,918 test rows) ---
  RMSE    naive 0.6359 -> model 0.5679   Δ -0.0680  95% CI [-0.0714, -0.0645]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2923 -> model 0.4069   Δ +0.1148  95% CI [+0.1042, +0.1257]  P(better)=1.00  유의하게 우세
--- seed 11  (110,918 test rows) ---
  RMSE    naive 0.6419 -> model 0.5757   Δ -0.0662  95% CI [-0.0695, -0.0631]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2985 -> model 0.3918   Δ +0.0934  95% CI [+0.0838, +0.1034]  P(better)=1.00  유의하게 우세
--- seed 12  (110,918 test rows) ---
  RMSE    naive 0.6376 -> model 0.5706   Δ -0.0669  95% CI [-0.0702, -0.0637]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2942 -> model 0.3895   Δ +0.0952  95% CI [+0.0852, +0.1056]  P(better)=1.00  유의하게 우세
--- seed 13  (110,918 test rows) ---
  RMSE    naive 0.6378 -> model 0.5693   Δ -0.0684  95% CI [-0.0716, -0.0651]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2946 -> model 0.3993   Δ +0.1046  95% CI [+0.0949, +0.1145]  P(better)=1.00  유의하게 우세
--- seed 14  (110,918 test rows) ---
  RMSE    naive 0.6340 -> model 0.5675   Δ -0.0666  95% CI [-0.0699, -0.0632]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2982 -> model 0.3991   Δ +0.1008  95% CI [+0.0910, +0.1106]  P(better)=1.00  유의하게 우세
--- seed 15  (110,918 test rows) ---
  RMSE    naive 0.6388 -> model 0.5719   Δ -0.0669  95% CI [-0.0704, -0.0636]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.3011 -> model 0.3994   Δ +0.0982  95% CI [+0.0885, +0.1083]  P(better)=1.00  유의하게 우세
--- seed 16  (110,918 test rows) ---
  RMSE    naive 0.6319 -> model 0.5670   Δ -0.0649  95% CI [-0.0683, -0.0616]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2954 -> model 0.3988   Δ +0.1035  95% CI [+0.0940, +0.1127]  P(better)=1.00  유의하게 우세
--- seed 17  (110,918 test rows) ---
  RMSE    naive 0.6392 -> model 0.5717   Δ -0.0674  95% CI [-0.0712, -0.0637]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2942 -> model 0.3962   Δ +0.1019  95% CI [+0.0909, +0.1121]  P(better)=1.00  유의하게 우세
--- seed 18  (110,918 test rows) ---
  RMSE    naive 0.6397 -> model 0.5735   Δ -0.0661  95% CI [-0.0697, -0.0623]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2959 -> model 0.3939   Δ +0.0978  95% CI [+0.0870, +0.1087]  P(better)=1.00  유의하게 우세
--- seed 19  (110,918 test rows) ---
  RMSE    naive 0.6409 -> model 0.5727   Δ -0.0682  95% CI [-0.0715, -0.0650]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2953 -> model 0.4007   Δ +0.1052  95% CI [+0.0946, +0.1157]  P(better)=1.00  유의하게 우세
--- seed 2  (110,918 test rows) ---
  RMSE    naive 0.6367 -> model 0.5738   Δ -0.0630  95% CI [-0.0668, -0.0595]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2967 -> model 0.3991   Δ +0.1023  95% CI [+0.0917, +0.1134]  P(better)=1.00  유의하게 우세
--- seed 20  (110,918 test rows) ---
  RMSE    naive 0.6365 -> model 0.5721   Δ -0.0643  95% CI [-0.0679, -0.0607]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2956 -> model 0.3963   Δ +0.1008  95% CI [+0.0906, +0.1112]  P(better)=1.00  유의하게 우세
--- seed 21  (110,918 test rows) ---
  RMSE    naive 0.6380 -> model 0.5707   Δ -0.0672  95% CI [-0.0706, -0.0636]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2990 -> model 0.3937   Δ +0.0946  95% CI [+0.0842, +0.1047]  P(better)=1.00  유의하게 우세
--- seed 22  (110,918 test rows) ---
  RMSE    naive 0.6404 -> model 0.5727   Δ -0.0677  95% CI [-0.0713, -0.0639]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2983 -> model 0.4008   Δ +0.1025  95% CI [+0.0926, +0.1127]  P(better)=1.00  유의하게 우세
--- seed 23  (110,918 test rows) ---
  RMSE    naive 0.6419 -> model 0.5716   Δ -0.0703  95% CI [-0.0735, -0.0670]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2992 -> model 0.4021   Δ +0.1028  95% CI [+0.0933, +0.1126]  P(better)=1.00  유의하게 우세
--- seed 24  (110,918 test rows) ---
  RMSE    naive 0.6375 -> model 0.5710   Δ -0.0664  95% CI [-0.0698, -0.0630]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2948 -> model 0.3916   Δ +0.0968  95% CI [+0.0867, +0.1068]  P(better)=1.00  유의하게 우세
--- seed 25  (110,918 test rows) ---
  RMSE    naive 0.6336 -> model 0.5657   Δ -0.0679  95% CI [-0.0712, -0.0646]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2997 -> model 0.4011   Δ +0.1012  95% CI [+0.0920, +0.1107]  P(better)=1.00  유의하게 우세
--- seed 26  (110,918 test rows) ---
  RMSE    naive 0.6397 -> model 0.5732   Δ -0.0666  95% CI [-0.0703, -0.0630]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2972 -> model 0.3973   Δ +0.1001  95% CI [+0.0904, +0.1101]  P(better)=1.00  유의하게 우세
--- seed 27  (110,918 test rows) ---
  RMSE    naive 0.6373 -> model 0.5679   Δ -0.0694  95% CI [-0.0727, -0.0660]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2985 -> model 0.3959   Δ +0.0973  95% CI [+0.0876, +0.1084]  P(better)=1.00  유의하게 우세
--- seed 28  (110,918 test rows) ---
  RMSE    naive 0.6398 -> model 0.5695   Δ -0.0702  95% CI [-0.0737, -0.0668]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.3037 -> model 0.4030   Δ +0.0990  95% CI [+0.0892, +0.1086]  P(better)=1.00  유의하게 우세
--- seed 29  (110,918 test rows) ---
  RMSE    naive 0.6394 -> model 0.5719   Δ -0.0675  95% CI [-0.0709, -0.0640]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.3008 -> model 0.4011   Δ +0.1001  95% CI [+0.0892, +0.1112]  P(better)=1.00  유의하게 우세
--- seed 3  (110,918 test rows) ---
  RMSE    naive 0.6382 -> model 0.5747   Δ -0.0635  95% CI [-0.0666, -0.0605]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2964 -> model 0.3978   Δ +0.1013  95% CI [+0.0924, +0.1104]  P(better)=1.00  유의하게 우세
--- seed 4  (110,918 test rows) ---
  RMSE    naive 0.6363 -> model 0.5720   Δ -0.0642  95% CI [-0.0671, -0.0613]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2977 -> model 0.3946   Δ +0.0967  95% CI [+0.0875, +0.1060]  P(better)=1.00  유의하게 우세
--- seed 5  (110,918 test rows) ---
  RMSE    naive 0.6430 -> model 0.5770   Δ -0.0659  95% CI [-0.0695, -0.0624]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2928 -> model 0.3937   Δ +0.1010  95% CI [+0.0907, +0.1108]  P(better)=1.00  유의하게 우세
--- seed 6  (110,918 test rows) ---
  RMSE    naive 0.6407 -> model 0.5722   Δ -0.0684  95% CI [-0.0718, -0.0651]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.3022 -> model 0.3998   Δ +0.0975  95% CI [+0.0875, +0.1076]  P(better)=1.00  유의하게 우세
--- seed 7  (110,918 test rows) ---
  RMSE    naive 0.6395 -> model 0.5733   Δ -0.0662  95% CI [-0.0695, -0.0628]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2938 -> model 0.3949   Δ +0.1013  95% CI [+0.0909, +0.1118]  P(better)=1.00  유의하게 우세
--- seed 8  (110,918 test rows) ---
  RMSE    naive 0.6375 -> model 0.5709   Δ -0.0665  95% CI [-0.0699, -0.0631]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2952 -> model 0.3937   Δ +0.0987  95% CI [+0.0887, +0.1086]  P(better)=1.00  유의하게 우세
--- seed 9  (110,918 test rows) ---
  RMSE    naive 0.6404 -> model 0.5735   Δ -0.0668  95% CI [-0.0703, -0.0635]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.2929 -> model 0.3970   Δ +0.1041  95% CI [+0.0940, +0.1143]  P(better)=1.00  유의하게 우세

==============================================================================
LPO — 30개 seed 종합 (각 seed는 다른 split + 다른 초기화)
==============================================================================
  RMSE     Δ 평균 -0.0667  (seed 간 표준편차 0.0019)  모델 우세 30/30 seed  · 1-표본 t 검정 p=0.000
  drug_r   Δ 평균 +0.1008  (seed 간 표준편차 0.0041)  모델 우세 30/30 seed  · 1-표본 t 검정 p=0.000

  seed 내 bootstrap에서 유의: RMSE 30/30 · drug_r 30/30

  판정: 유의 — 모델이 floor 를 넘었다고 주장할 수 있다.
  (근거: 우세 30/30 · t p=0.000 · 부호검정 p=0.000 · seed 내 유의 30/30)

wrote $DRP_ROOT/results/stepc_GDSC2_PRISM_LPO/bootstrap_LPO.json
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
