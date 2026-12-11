#!/usr/bin/env bash
# Build the baseline table for a dataset and publish it into the control repo,
# so it can be read from a phone.
#
#   05_report.sh <DATASET> [min_n]
#   05_report.sh GDSC2
#
# Queueable from anywhere:
#     script: 05_report.sh
#     args: GDSC2
#
# This exists because 04_summarize_baselines.py needs the timestamped run
# directories as arguments, and you cannot know those from outside. Here the
# run dirs are discovered by looking for every base_*/<DATASET> tree that has a
# LPO/LCO/LDO subdirectory, newest first. One job, no paths to guess.

set -uo pipefail

ROOT="${DRP_ROOT:-$HOME/drp}"
# Set by jobd to its own clone; falls back to the human clone when run by hand.
CTL="${DRP_CONTROL:-$ROOT/control}"
DATASET="${1:-GDSC2}"
MIN_N="${2:-5}"

case "$DATASET" in
    *[!A-Za-z0-9_]*|'') echo "FATAL: bad dataset name: $DATASET"; exit 2 ;;
esac

echo "dataset : $DATASET"
echo "min_n   : $MIN_N"

# Newest run dir per split mode. A later run of the same mode supersedes an
# earlier one; without this, a re-run would appear twice in the table.
declare -A PICK
for d in $(ls -1dt "$ROOT"/results/base_* 2>/dev/null); do
    [ -d "$d/$(basename "$d")/$DATASET" ] || continue
    BASE="$d/$(basename "$d")/$DATASET"
    for m in LPO LCO LDO; do
        if [ -d "$BASE/$m" ] && [ -z "${PICK[$m]:-}" ]; then
            PICK[$m]="$BASE"
            echo "  $m  <- $BASE"
        fi
    done
done

DIRS=()
for m in LPO LCO LDO; do
    [ -n "${PICK[$m]:-}" ] && DIRS+=("${PICK[$m]}")
done
# The same BASE can hold several modes; de-duplicate so each is passed once.
mapfile -t DIRS < <(printf '%s\n' "${DIRS[@]:-}" | grep -v '^$' | sort -u)

if [ "${#DIRS[@]}" -eq 0 ]; then
    echo "FATAL: no completed $DATASET runs found under $ROOT/results"
    exit 1
fi

OUT="$ROOT/results/baseline_${DATASET}.txt"
CSV="$ROOT/results/baseline_${DATASET}.csv"

# shellcheck disable=SC1090
source "$ROOT/env.sh"
python "$ROOT/scripts/04_summarize_baselines.py" "${DIRS[@]}" \
    --min-n "$MIN_N" --csv "$CSV" | tee "$OUT"
RC=${PIPESTATUS[0]}
[ "$RC" -eq 0 ] || { echo "FATAL: summarizer exited $RC"; exit "$RC"; }

# Publish into the control repo. jobd pushes whatever changed after this job,
# so the table lands on GitHub without another step.
if [ -d "$CTL/.git" ]; then
    mkdir -p "$CTL/results"
    {
        echo "# ${DATASET} baseline table"
        echo
        echo "_generated $(date -Is) on $(hostname)_"
        echo
        echo 'Step C는 이 표의 LDO 열을 넘어야 한다. naive mean-effects가 floor이고,'
        echo '격차는 fold 간 표준편차와 비교해서 읽는다. 표준편차 안쪽의 차이는 우위가 아니다.'
        echo
        echo '```'
        cat "$OUT"
        echo '```'
    } > "$CTL/results/baseline_${DATASET}.md"
    cp -f "$CSV" "$CTL/results/baseline_${DATASET}.csv" 2>/dev/null || true
    echo
    echo "published: control/results/baseline_${DATASET}.md"
else
    echo "NOTE: no control repo at $CTL; table left at $OUT"
fi
