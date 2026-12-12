# 조건부 f_theta — 약물 cluster bootstrap 판정

_08_paired_bootstrap.py · 2026-11-30T16:52:22+09:00_

tau 는 보정 절반에서 선택하고 반대 절반에서 평가했다. 분할 단위는 scaffold.
gate_vs_ungated 가 유의하면 주장은 성능이 아니라 구조에 관한 것이 된다 —
상호작용 항은 모든 예측에 들어갈 것이 아니라 조건 뒤에 있어야 한다.

```
########## gate_GDSC2_PRISM_LDO_gate_vs_ungated [16:30:38]
==============================================================================
  RMSE     Δ 평균 -0.0021  (seed 간 표준편차 0.0031)  모델 우세 27/30 seed  · 1-표본 t 검정 p=0.001
  drug_r   Δ 평균 +0.0074  (seed 간 표준편차 0.0076)  모델 우세 29/30 seed  · 1-표본 t 검정 p=0.000

  seed 내 bootstrap에서 유의: RMSE 21/30 · drug_r 16/30

  판정: 유의 — 모델이 floor 를 넘었다고 주장할 수 있다.
  (근거: 우세 27/30 · t p=0.001 · 부호검정 p=0.000 · seed 내 유의 21/30)

wrote $DRP_ROOT/results/gate_GDSC2_PRISM_LDO_gate_vs_ungated/bootstrap.json
########## gate_GDSC2_PRISM_LDO_gate_vs_floor [16:41:12]
==============================================================================
  RMSE     Δ 평균 -0.0032  (seed 간 표준편차 0.0034)  모델 우세 25/30 seed  · 1-표본 t 검정 p=0.000
  drug_r   Δ 평균 +0.0070  (seed 간 표준편차 0.0082)  모델 우세 23/30 seed  · 1-표본 t 검정 p=0.000

  seed 내 bootstrap에서 유의: RMSE 23/30 · drug_r 9/30

  판정: 유의 — 모델이 floor 를 넘었다고 주장할 수 있다.
  (근거: 우세 25/30 · t p=0.000 · 부호검정 p=0.000 · seed 내 유의 23/30)

wrote $DRP_ROOT/results/gate_GDSC2_PRISM_LDO_gate_vs_floor/bootstrap.json
ALL_DONE 2026-11-30T16:51:55+09:00
```
