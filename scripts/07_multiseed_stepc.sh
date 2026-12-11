#!/usr/bin/env bash
# Run Step C over many seeds and decide, with a paired bootstrap, whether it
# actually beats its own naive floor. One job instead of ten.
#
#   07_multiseed_stepc.sh <DATASET> <MODE> [N_SEEDS] [extra args for 03...]
#   07_multiseed_stepc.sh GDSC2 LDO 10 --scaffold-ldo
#
# Queueable:
#     script: 07_multiseed_stepc.sh
#     args: GDSC2 LDO 10 --scaffold-ldo
#
# Each seed changes BOTH the split and the initialisation, which is what makes
# the spread across seeds a fair answer to "would this survive a different
# split?". The design rule this enforces: a gap inside that spread is not a win.
#
# Results land in $DRP_ROOT/results/stepc_<DATASET>_<MODE>/ and a summary is
# published into the control repo so it can be read from a phone.

set -uo pipefail

ROOT="${DRP_ROOT:-$HOME/drp}"
# Set by jobd to its own clone; falls back to the human clone when run by hand.
CTL="${DRP_CONTROL:-$ROOT/control}"
NOTIFY="$ROOT/scripts/notify.sh"

DATASET="${1:-GDSC2}"
MODE="${2:-LDO}"
N="${3:-10}"
shift 3 2>/dev/null || shift $#
EXTRA=()
TAG=""
# `--tag NAME` is consumed here, not passed to 03: it suffixes the output
# directory so a second hyperparameter setting does not land in the first
# one's folder. Without it this script would see the existing seeds and skip
# every one of them, silently reporting the OLD run as the new result.
while [ $# -gt 0 ]; do
    if [ "$1" = "--tag" ] && [ -n "${2:-}" ]; then TAG="_$2"; shift 2; continue; fi
    EXTRA+=("$1"); shift
done

case "$DATASET" in *[!A-Za-z0-9_]*|'') echo "FATAL: bad dataset: $DATASET"; exit 2 ;; esac
case "$MODE" in LPO|LCO|LDO) ;; *) echo "FATAL: mode must be LPO|LCO|LDO, got $MODE"; exit 2 ;; esac
case "$N" in ''|*[!0-9]*) echo "FATAL: seed count must be a number, got $N"; exit 2 ;; esac

DATA="$ROOT/data/processed/$DATASET"
OUT="$ROOT/results/stepc_${DATASET}_${MODE}${TAG}"
mkdir -p "$OUT"

for f in pairs.parquet cell_feat.npz drug_feat.npz; do
    [ -f "$DATA/$f" ] || {
        echo "FATAL: $DATA/$f not found."
        echo "  Run 06_prepare_stepc_data.py $DATASET first:"
        echo "    script: 06_prepare_stepc_data.py"
        echo "    args: $DATASET"
        exit 1
    }
done

# shellcheck disable=SC1090
source "$ROOT/env.sh"

echo "dataset : $DATASET"
echo "mode    : $MODE"
echo "seeds   : 0..$((N - 1))"
echo "extra   : ${EXTRA[*]:-(없음)}"
echo "tag     : ${TAG:-(없음)}"
echo "out     : $OUT"
[ -f "$DATA/manifest.json" ] && { echo "--- 입력 manifest ---"; cat "$DATA/manifest.json"; }
echo

FAILED=0
for ((s = 0; s < N; s++)); do
    if [ -f "$OUT/preds_${MODE}_seed${s}.npz" ]; then
        echo "### seed $s — 이미 있음, 건너뜀"
        continue
    fi
    echo "### seed $s / $((N - 1))  [$(date +%H:%M:%S)]"
    python "$ROOT/scripts/03_train_meanfx.py" \
        --pairs "$DATA/pairs.parquet" \
        --cell-feat "$DATA/cell_feat.npz" \
        --drug-feat "$DATA/drug_feat.npz" \
        --test-mode "$MODE" --seed "$s" --out "$OUT" \
        "${EXTRA[@]}" 2>&1 | grep -vE '^  ep[0-9 ]'
    RC=${PIPESTATUS[0]}
    if [ "$RC" -ne 0 ]; then
        echo "  !! seed $s 실패 (rc=$RC)"
        FAILED=$((FAILED + 1))
    fi
done

DONE=$(ls -1 "$OUT"/preds_${MODE}_seed*.npz 2>/dev/null | wc -l)
echo
echo "완료 $DONE/$N seed (실패 $FAILED)"
[ "$DONE" -ge 2 ] || { echo "FATAL: bootstrap 하려면 seed가 2개 이상 필요하다"; exit 1; }

echo
echo "########## paired bootstrap ##########"
# 이전 요약을 지우지 않는다. seed 를 늘려 다시 돌리면 이 디렉터리의 요약이
# 새 seed 수로 덮어써지는데, 2026-11-30 의 30 seed 실행이 그렇게 10 seed 요약
# (+0.0000, p=0.929)을 지웠고 2026-12-11 에야 seed 0-9 로 복원했다.
# 규칙 raw-preserved.
for f in "$OUT/bootstrap_${MODE}.txt" "$OUT/bootstrap_${MODE}.json"; do
    [ -e "$f" ] && mv "$f" "${f%.*}.prev_$(date +%Y%m%d_%H%M%S).${f##*.}"
done
python "$ROOT/scripts/08_paired_bootstrap.py" "$OUT" --mode "$MODE" \
    --json "$OUT/bootstrap_${MODE}.json" > "$OUT/bootstrap_${MODE}.txt" 2>&1
BRC=$?
cat "$OUT/bootstrap_${MODE}.txt"
[ "$BRC" -eq 0 ] || { echo "FATAL: bootstrap exited $BRC"; exit "$BRC"; }

# --- publish so it is readable from outside ---------------------------------
if [ -d "$CTL/.git" ]; then
    mkdir -p "$CTL/results"
    MD="$CTL/results/stepc_${DATASET}_${MODE}${TAG}.md"
    {
        echo "# Step C vs naive floor — ${DATASET} / ${MODE}"
        echo
        echo "_generated $(date -Is) on $(hostname) · ${DONE} seeds_"
        echo
        echo '각 seed는 다른 split과 다른 초기화를 쓴다. seed 간 표준편차 안쪽의'
        echo '차이는 우위가 아니다. 95% 구간이 0을 포함하면 주장하지 않는다.'
        echo
        echo '```'
        cat "$OUT/bootstrap_${MODE}.txt"
        echo '```'
        [ -f "$DATA/manifest.json" ] && {
            echo
            echo '## 입력'
            echo '```json'
            cat "$DATA/manifest.json"
            echo '```'
        }
    } > "$MD"
    echo
    echo "published: control/results/stepc_${DATASET}_${MODE}.md"
fi

VERDICT="$(grep -m1 '판정:' "$OUT/bootstrap_${MODE}.txt" || echo '판정 미상')"
[ -x "$NOTIFY" ] && "$NOTIFY" ok "Step C 다중 seed 완료 — ${DATASET}/${MODE}" \
    "${DONE}개 seed, 실패 ${FAILED}
${VERDICT}" >/dev/null 2>&1
exit 0
