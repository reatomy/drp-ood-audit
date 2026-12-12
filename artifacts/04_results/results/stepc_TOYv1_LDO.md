# Step C vs naive floor — TOYv1 / LDO

_generated 2026-11-11T14:15:19+09:00 on analysis-server · 4 seeds_

각 seed는 다른 split과 다른 초기화를 쓴다. seed 간 표준편차 안쪽의
차이는 우위가 아니다. 95% 구간이 0을 포함하면 주장하지 않는다.

```
4 seed(s) for LDO: 0, 1, 2, 3

--- seed 0  (478 test rows) ---
  RMSE    naive 0.2115 -> model 0.2178   Δ +0.0063  95% CI [+0.0055, +0.0070]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.5182 -> model 0.5177   Δ -0.0006  95% CI [-0.0060, +0.0055]  P(better)=0.41  불명확
--- seed 1  (559 test rows) ---
  RMSE    naive 0.1460 -> model 0.1544   Δ +0.0084  95% CI [+0.0056, +0.0111]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.5108 -> model 0.5093   Δ -0.0015  95% CI [-0.0087, +0.0055]  P(better)=0.35  불명확
--- seed 2  (522 test rows) ---
  RMSE    naive 0.1424 -> model 0.1497   Δ +0.0073  95% CI [+0.0030, +0.0115]  P(better)=0.00  유의하게 열세
  drug_r  naive 0.4946 -> model 0.4878   Δ -0.0068  95% CI [-0.0396, +0.0286]  P(better)=0.35  불명확
--- seed 3  (481 test rows) ---
  RMSE    naive 0.2240 -> model 0.2169   Δ -0.0070  95% CI [-0.0086, -0.0054]  P(better)=1.00  유의하게 우세
  drug_r  naive 0.5390 -> model 0.5451   Δ +0.0061  95% CI [+0.0009, +0.0108]  P(better)=0.99  유의하게 우세

==============================================================================
LDO — 4개 seed 종합 (각 seed는 다른 split + 다른 초기화)
==============================================================================
  RMSE     Δ 평균 +0.0037  (seed 간 표준편차 0.0072)  모델 우세 1/4 seed  · 1-표본 t 검정 p=0.380
  drug_r   Δ 평균 -0.0007  (seed 간 표준편차 0.0053)  모델 우세 1/4 seed  · 1-표본 t 검정 p=0.815

  seed 내 bootstrap에서 유의: RMSE 1/4 · drug_r 1/4

  판정: floor를 넘었다고 주장할 수 없다. 차이가 split·초기화 변동 안에 있다.
  주의: seed 4개는 적다. 설계안 기준은 10개 이상이다.

wrote $DRP_ROOT/results/stepc_TOYv1_LDO/bootstrap_LDO.json
```

## 입력
```json
{
  "dataset": "TOYv1",
  "label": "AUC_curvecurator",
  "drug_features": "chemberta",
  "gene_list": "landmark_genes",
  "add_omics": [],
  "standardized": true,
  "n_pairs": 2614,
  "n_cells": 88,
  "n_drugs": 36,
  "cell_dim": 13,
  "drug_dim": 768,
  "smiles_coverage": "35/36"
}```
