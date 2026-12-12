# TOYv1 baseline table

_generated 2026-11-11T14:05:39+09:00 on analysis-server_

Step C는 이 표의 LDO 열을 넘어야 한다. naive mean-effects가 floor이고,
격차는 fold 간 표준편차와 비교해서 읽는다. 표준편차 안쪽의 차이는 우위가 아니다.

```

============================================================================================
LPO   (낮은 RMSE 순 · 7-fold 평균 ± 표준편차)
============================================================================================
model                                     RMSE          drug_r          cell_r  vs floor
--------------------------------------------------------------------------------------------
GradientBoosting                1.6524±0.0820  0.4368±0.0401  0.6565±0.2539  ↓0.0361
MultiViewLightGBM               1.6720±0.0793  0.4225±0.0684  0.6534±0.2387  ↓0.0166
NaiveMeanEffectsPredictor       1.6886±0.0690  0.3932±0.0487  0.6327±0.2741    <<< FLOOR
ElasticNet                      1.7004±0.0770  0.3449±0.0562  0.6788±0.2461  ↑0.0118  (floor 못 넘음)
Lasso                           1.7079±0.0839  0.3458±0.0565  0.6560±0.2414  ↑0.0193  (floor 못 넘음)
RandomForest                    1.7276±0.0727  0.3518±0.0473  0.6033±0.2521  ↑0.0391  (floor 못 넘음)
MultiViewXGBoost                1.7280±0.0903  0.3798±0.0570  0.6893±0.2408  ↑0.0394  (floor 못 넘음)
KNNRegressor                    1.7793±0.0513  0.2416±0.0525  0.5575±0.3039  ↑0.0907  (floor 못 넘음)
NaiveDrugMeanPredictor          1.7793±0.0705     nan±nan     0.6327±0.2741  ↑0.0907  (floor 못 넘음)
NaiveTissueDrugMeanPredictor    2.1071±0.0940  0.1499±0.0620  0.4508±0.3602  ↑0.4185  (floor 못 넘음)
NaiveCellLineMeanPredictor      2.5047±0.1402  0.3932±0.0487     nan±nan     ↑0.8161  (floor 못 넘음)
NaiveTissueMeanPredictor        2.5098±0.1370  0.3032±0.0376     nan±nan     ↑0.8212  (floor 못 넘음)

  floor(NaiveMeanEffects): RMSE 1.6886 · drug_r 0.3932
  그룹 수: 약물 26개 · 세포주 2개 (각 fold에서 5개 이상 관측된 그룹만)

============================================================================================
LCO   (낮은 RMSE 순 · 7-fold 평균 ± 표준편차)
============================================================================================
model                                     RMSE          drug_r          cell_r  vs floor
--------------------------------------------------------------------------------------------
ElasticNet                      1.7386±0.1906  0.3037±0.1640  0.7305±0.0415  ↓0.0298
Lasso                           1.7428±0.1883  0.3028±0.1646  0.7303±0.0428  ↓0.0256
KNNRegressor                    1.7622±0.1776  0.2460±0.0955  0.7288±0.0362  ↓0.0062
NaiveMeanEffectsPredictor       1.7684±0.1526  0.2419±0.0890  0.7291±0.0418    <<< FLOOR
RandomForest                    1.7702±0.1539  0.2065±0.1070  0.7333±0.0375  ↑0.0018  (floor 못 넘음)
NaiveDrugMeanPredictor          1.7748±0.1509     nan±nan     0.7291±0.0418  ↑0.0064  (floor 못 넘음)
MultiViewXGBoost                1.8340±0.1388  0.2165±0.1070  0.7088±0.0298  ↑0.0656  (floor 못 넘음)
MultiViewLightGBM               1.8482±0.1491  0.1811±0.1316  0.7305±0.0376  ↑0.0798  (floor 못 넘음)
GradientBoosting                1.8588±0.1627  0.1913±0.1127  0.7258±0.0333  ↑0.0905  (floor 못 넘음)
NaiveTissueDrugMeanPredictor    2.0596±0.1864  0.1927±0.0726  0.6261±0.0629  ↑0.2912  (floor 못 넘음)
NaiveTissueMeanPredictor        2.5402±0.1305  0.2419±0.0890     nan±nan     ↑0.7718  (floor 못 넘음)
NaiveCellLineMeanPredictor      2.5487±0.1396     nan±nan        nan±nan     ↑0.7803  (floor 못 넘음)

  floor(NaiveMeanEffects): RMSE 1.7684 · drug_r 0.2419
  그룹 수: 약물 28개 · 세포주 12개 (각 fold에서 5개 이상 관측된 그룹만)

============================================================================================
LDO   (낮은 RMSE 순 · 7-fold 평균 ± 표준편차)
============================================================================================
model                                     RMSE          drug_r          cell_r  vs floor
--------------------------------------------------------------------------------------------
NaiveCellLineMeanPredictor      2.4527±0.5737  0.4247±0.0763     nan±nan     ↓0.0004
NaiveMeanEffectsPredictor       2.4530±0.5740  0.4195±0.1078     nan±nan       <<< FLOOR
NaiveTissueMeanPredictor        2.4865±0.5773  0.2784±0.0856     nan±nan     ↑0.0335  (floor 못 넘음)
NaiveDrugMeanPredictor          2.5286±0.5821     nan±nan        nan±nan     ↑0.0756  (floor 못 넘음)
NaiveTissueDrugMeanPredictor    2.5286±0.5821     nan±nan        nan±nan     ↑0.0756  (floor 못 넘음)
KNNRegressor                    2.5339±0.8298  0.2525±0.0863  0.0626±0.2453  ↑0.0809  (floor 못 넘음)
RandomForest                    2.6015±0.7460  0.3576±0.0592  0.2634±0.3684  ↑0.1484  (floor 못 넘음)
ElasticNet                      2.6036±0.7256  0.2651±0.0897  0.0498±0.3145  ↑0.1506  (floor 못 넘음)
Lasso                           2.6227±0.5868  0.2762±0.0034 -0.1967±0.3182  ↑0.1697  (floor 못 넘음)
MultiViewLightGBM               2.6592±0.7026  0.3997±0.0807  0.1701±0.3710  ↑0.2062  (floor 못 넘음)
MultiViewXGBoost                2.6829±0.5884  0.3708±0.0495  0.0781±0.3170  ↑0.2299  (floor 못 넘음)
GradientBoosting                2.8424±0.6272  0.3014±0.0805  0.1155±0.3524  ↑0.3894  (floor 못 넘음)

  floor(NaiveMeanEffects): RMSE 2.4530 · drug_r 0.4195
  그룹 수: 약물 5개 · 세포주 0개 (각 fold에서 5개 이상 관측된 그룹만)

wrote $DRP_ROOT/results/baseline_TOYv1.csv
```
