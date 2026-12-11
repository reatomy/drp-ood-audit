#!/usr/bin/env bash
# local floor 대 모델의 쌍 bootstrap 을 _vslocal 덤프들에 돌린다.
#
# 왜 스크립트인가. jobd 는 저장소에서 셸을 받지 않는다 - 미리 깔아둔
# 스크립트만 인자를 바꿔 실행한다. 루프를 args 에 넣을 수 없으므로
# 루프를 여기 둔다.
#
# 인자로 results/ 아래 디렉터리 이름을 주면 그것만, 없으면 전부 돈다.
# 08 은 건드리지 않는다 - RMSE 는 행 bootstrap, per-drug r 은 약물
# cluster bootstrap 이고, 이 저장소에서 가장 섬세한 스크립트다.
#
# 전체 출력을 보존한다. 요약만 남기면 나중에 다시 캘 수 없고, 그러면
# 30분 계산을 또 돌려야 한다.
set -u
source "$HOME/drp/env.sh"
cd "${DRP_ROOT:-$HOME/drp}" || exit 1

if [ "$#" -gt 0 ]; then
    dirs=("$@")
else
    mapfile -t dirs < <(cd results && ls -d xsboot_*_vslocal 2>/dev/null)
fi

# 실행마다 새 파일. 예전에는 고정 이름 results/boot_vslocal_full.txt 를 실행마다
# 비우고(: > "$OUT") 다시 썼고, 2026-12-09 LDO 실행이 LPO·LCO 9개의 원 출력을
# 지웠다 -- 요약 표만 남고 그 근거는 사라졌다 (2026-12-11 재생성). 규칙 raw-preserved.
OUT="results/boot_vslocal_full_$(date +%Y%m%d_%H%M%S).txt"
rc_all=0
for d in "${dirs[@]}"; do
    p="results/${d#results/}"
    if [ ! -d "$p" ]; then
        printf "\n===== %s =====\n[skip] 디렉터리 없음: %s\n" "$d" "$p" | tee -a "$OUT"
        rc_all=1
        continue
    fi
    m=LPO
    case "$d" in *LCO*) m=LCO ;; *LDO*) m=LDO ;; esac
    printf "\n===== %s  (mode %s) =====\n" "$d" "$m" | tee -a "$OUT"
    if ! python3 scripts/08_paired_bootstrap.py "$p" --mode "$m" 2>&1 | tee -a "$OUT"; then
        rc_all=1
        echo "[rc!=0] $d" | tee -a "$OUT"
    fi
done

printf "\n전체 출력은 %s 에 남았다 (서버 보존용).\n" "$OUT" | tee -a "$OUT"
exit "$rc_all"
