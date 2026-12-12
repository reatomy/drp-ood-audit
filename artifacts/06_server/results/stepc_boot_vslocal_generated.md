| 방향 · split | 부분 | RMSE Δ (seed 간 sd, 모델 우세, t p) | drug_r Δ (seed 간 sd, 모델 우세, t p) | seed 내 유의 (RMSE · drug_r) | 08 판정 | 출처 |
|---|---|---|---|---|---|---|
| GDSC1 LPO → GDSC2 | full | +0.0726 (sd 0.0012, 0/10, t p=0.000) | -0.0760 (sd 0.0065, 0/10, t p=0.000) | 0/10 · 0/10 | 유의하게 열세 | `boot_vslocal_rerun9_20261211.txt:177` |
| GDSC1 LPO → GDSC2 | 본 약물 | +0.0530 (sd 0.0013, 0/10, t p=0.000) | +0.0094 (sd 0.0107, 9/10, t p=0.021) | 0/10 · 0/10 | 유의하게 열세 | `boot_vslocal_rerun9_20261211.txt:223` |
| GDSC1 LPO → GDSC2 | 미지 약물 | +0.0784 (sd 0.0015, 0/10, t p=0.000) | -0.1561 (sd 0.0045, 0/10, t p=0.000) | 0/10 · 0/10 | 유의하게 열세 | `boot_vslocal_rerun9_20261211_part2.txt:39` |
| GDSC2 LCO → GDSC1 | full | +0.0750 (sd 0.0007, 0/10, t p=0.000) | -0.1892 (sd 0.0260, 0/10, t p=0.000) | 0/10 · 0/10 | 유의하게 열세 | `boot_vslocal_rerun9_20261211_part2.txt:85` |
| GDSC2 LCO → GDSC1 | 본 약물 | +0.0318 (sd 0.0010, 0/10, t p=0.000) | -0.1442 (sd 0.0295, 0/10, t p=0.000) | 0/10 · 0/10 | 유의하게 열세 | `boot_vslocal_rerun9_20261211_part2.txt:131` |
| GDSC2 LCO → GDSC1 | 미지 약물 | +0.0849 (sd 0.0008, 0/10, t p=0.000) | -0.2328 (sd 0.0307, 0/10, t p=0.000) | 0/10 · 0/10 | 유의하게 열세 | `boot_vslocal_rerun9_20261211_part2.txt:177` |
| GDSC2 LDO → GDSC1 | full | +0.0775 (sd 0.0017, 0/10, t p=0.000) | -0.1258 (sd 0.0214, 0/10, t p=0.000) | 0/10 · 0/10 | 유의하게 열세 | `boot_vslocal_full.txt:39` |
| GDSC2 LDO → GDSC1 | 본 약물 | +0.0531 (sd 0.0046, 0/10, t p=0.000) | -0.0905 (sd 0.0233, 0/10, t p=0.000) | 0/10 · 0/10 | 유의하게 열세 | `boot_vslocal_full.txt:84` |
| GDSC2 LDO → GDSC1 | 미지 약물 | +0.0836 (sd 0.0014, 0/10, t p=0.000) | -0.1900 (sd 0.0324, 0/10, t p=0.000) | 0/10 · 0/10 | 유의하게 열세 | `boot_vslocal_full.txt:129` |
| GDSC2 LPO → GDSC1 | full | +0.0771 (sd 0.0005, 0/10, t p=0.000) | -0.1327 (sd 0.0050, 0/10, t p=0.000) | 0/10 · 0/10 | 유의하게 열세 | `boot_vslocal_rerun9_20261211.txt:39` |
| GDSC2 LPO → GDSC1 | 본 약물 | +0.0313 (sd 0.0009, 0/10, t p=0.000) | -0.0049 (sd 0.0064, 3/10, t p=0.038) | 0/10 · 0/10 | 유의하게 열세 | `boot_vslocal_rerun9_20261211.txt:85` |
| GDSC2 LPO → GDSC1 | 미지 약물 | +0.0876 (sd 0.0005, 0/10, t p=0.000) | -0.2339 (sd 0.0052, 0/10, t p=0.000) | 0/10 · 0/10 | 유의하게 열세 | `boot_vslocal_rerun9_20261211.txt:131` |

RMSE Δ > 0 (모델이 local floor 보다 나쁨): 12/12 행.

- boot_vslocal_rerun9_20261211.txt: xsboot_GDSC1_nz_LPO_GDSC2_unseen_vslocal — 요약 전에 끊긴 블록, 무시
