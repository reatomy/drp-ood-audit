# 게이트 교란 대조군 — 같은 평가 행에서 ungated 대 floor

_21_gate.py + 08_paired_bootstrap.py · 2026-11-30T17:18:33+09:00_

gated-vs-floor 가 유의한 것이 게이트 때문인지 평가 절반이라는 행
부분집합 때문인지 가린다. 원래의 ungated-vs-floor 는 전체 테스트
집합에서 Δ −0.0013 · p=0.055 였다.

```
### 21_gate 재실행 (세 번째 덤프 포함) [17:07:25]
==============================================================================
조건부 f_theta — GDSC2_PRISM / LDO / 30 seed
==============================================================================
  tau 는 보정 절반(약물 단위 분할)에서 선택 · 평가는 반대 절반
  선택된 분위 중앙값 0.80 · f_theta 를 켠 비율 25.8%

                   RMSE     floor 대비
  floor          0.9790      +0.0000
  ungated        0.9779      -0.0012
  gated          0.9758      -0.0032

  게이트 − 무조건: -0.0021  (게이트가 낫다)
  seed 별 게이트 우세: 27/30

  무조건 − floor (같은 평가 행): -0.0012  — 게이트 이득이 행 부분집합 효과인지 가리는 대조군

  유의성은 08_paired_bootstrap.py 가 판정한다 (약물 cluster bootstrap):
    08_paired_bootstrap.py $DRP_ROOT/results/gate_GDSC2_PRISM_LDO_gate_vs_floor --mode LDO
    08_paired_bootstrap.py $DRP_ROOT/results/gate_GDSC2_PRISM_LDO_gate_vs_ungated --mode LDO
    08_paired_bootstrap.py $DRP_ROOT/results/gate_GDSC2_PRISM_LDO_ungated_vs_floor --mode LDO

published: $DRP_ROOT/control/results/gate_GDSC2_PRISM_LDO.md

### 08 대조군 bootstrap [17:07:45]
==============================================================================
  RMSE     Δ 평균 -0.0012  (seed 간 표준편차 0.0047)  모델 우세 20/30 seed  · 1-표본 t 검정 p=0.185
  drug_r   Δ 평균 -0.0004  (seed 간 표준편차 0.0111)  모델 우세 12/30 seed  · 1-표본 t 검정 p=0.835

  seed 내 bootstrap에서 유의: RMSE 16/30 · drug_r 1/30

  판정: 없음 — 차이가 split·초기화 변동 안에 있다.
  (근거: 우세 20/30 · t p=0.185 · 부호검정 p=0.099 · seed 내 유의 16/30)

wrote $DRP_ROOT/results/gate_GDSC2_PRISM_LDO_ungated_vs_floor/bootstrap.json
ALL_DONE 2026-11-30T17:18:33+09:00
```
