#!/usr/bin/env bash
# Cross-study generalisation, IMPROVE protocol (승부처 2).
#
#   15_crossstudy.sh <TRAIN> <MODE> <MEASURE> <TEST1> [TEST2...]
#   15_crossstudy.sh CTRPv2 LPO AUC GDSC2 GDSC1 CCLE
#
# Queueable:
#     script: 15_crossstudy.sh
#     args: CTRPv2 LPO AUC GDSC2 GDSC1 CCLE
#
# Trains on TRAIN and additionally predicts on each TEST dataset, so the same
# fitted models are scored twice: inside the training study, and on studies they
# have never seen. IMPROVE (arXiv 2503.14356) reports both the absolute
# cross-study score and the DROP from the within-study score; the drop is the
# part that says whether a model generalises or has memorised one screen.
#
# Why CTRPv2 trains: 545 drugs against GDSC2's 287, and IMPROVE found it the
# best source dataset of the public screens.
#
# Overlap with the training study (cells / drugs):
#     GDSC2  577 / 84      GDSC1  577 / 113      CCLE  450 / 17
# CCLE carries 24 drugs in total, so its per-drug correlation rests on a
# handful of groups. Corroboration, not evidence.
#
# ---------------------------------------------------------------------------
# THE MEASURE TRAP, and why this script does not pass --measure the way
# 02_baselines.sh does.
#
# drevalpy appends "_curvecurator" to --measure only for the TRAINING dataset
# (utils.py: curve_curator=(not args.no_refitting) is passed to the main
# load_dataset call, while the cross-study loads use the default False). So
# `--measure AUC` with refitting on trains on AUC_curvecurator and scores the
# cross-study sets on the source AUC -- two different columns. They are not
# interchangeable: measured on this data, pearson(AUC, AUC_curvecurator) is
# 0.874 on CTRPv2, 0.929 GDSC2, 0.955 GDSC1, 0.960 CCLE, with the means
# differing by up to 0.043. A generalisation gap read off that pairing would be
# part axis error, and nothing downstream would complain.
#
# So: append the suffix here and turn refitting off. For the built-in Zenodo
# datasets --no_refitting changes nothing else -- loader.py line 569 returns the
# shipped csv for anything in AVAILABLE_DATASETS and only renames the column;
# actual curve fitting is reachable only for custom datasets with a _raw.csv.
# Both sides then read AUC_curvecurator, the same axis every earlier result and
# Step C already use.
# ---------------------------------------------------------------------------

set -euo pipefail
# The harness lives in its own Python 3.12 env; the torch venv is 3.14.
source "${DRP_EVAL_ENV_SH:-${DRP_ROOT:-$HOME/drp}/env_eval.sh}"

TRAIN="${1:-CTRPv2}"
MODE="${2:-LPO}"
MEASURE="${3:-AUC}"
shift 3 2>/dev/null || shift $#
TESTS=("$@")
[ "${#TESTS[@]}" -gt 0 ] || { echo "FATAL: 테스트 데이터셋을 하나 이상 지정하라"; exit 2; }

case "$TRAIN" in *[!A-Za-z0-9_]*|'') echo "FATAL: bad dataset: $TRAIN"; exit 2 ;; esac
case "$MODE" in LPO|LCO|LDO) ;; *) echo "FATAL: mode must be LPO|LCO|LDO"; exit 2 ;; esac
for t in "${TESTS[@]}"; do
    case "$t" in *[!A-Za-z0-9_]*|'') echo "FATAL: bad dataset: $t"; exit 2 ;; esac
    # NOT `[ ... ] && { ... }`: under set -e a false test makes the AND-list
    # fail, and that failure is the loop body's exit status. The && idiom only
    # exempts the command on its LEFT. Same trap that silently broke setup once.
    if [ "$t" = "$TRAIN" ]; then echo "FATAL: $t 은 학습 데이터셋이다"; exit 2; fi
done

# One column for every dataset (see THE MEASURE TRAP above).
case "$MEASURE" in
    *_curvecurator) COL="$MEASURE" ;;
    *)              COL="${MEASURE}_curvecurator" ;;
esac

DATA="$DRP_ROOT/data/drevalpy"

# Preflight: the column has to exist in every csv, or the 12-hour job dies at
# whichever hour drevalpy happens to touch that file.
for d in "$TRAIN" "${TESTS[@]}"; do
    f="$DATA/$d/$d.csv"
    [ -f "$f" ] || { echo "FATAL: $f 없음 — 데이터를 먼저 받아라"; exit 1; }
    head -1 "$f" | tr ',' '\n' | grep -qx "$COL" \
        || { echo "FATAL: $d 에 '$COL' 컬럼이 없다"; exit 1; }
done
echo "preflight: $COL 컬럼이 $TRAIN + ${TESTS[*]} 전부에 존재"

RUN="xs_$(date +%Y%m%d_%H%M)"
OUT="$DRP_ROOT/results/$RUN"
LOG="$DRP_ROOT/logs/${RUN}_${TRAIN}_${MODE}.log"
mkdir -p "$OUT" "$DRP_ROOT/logs"

NAIVE="NaiveMeanEffectsPredictor NaiveDrugMeanPredictor NaiveCellLineMeanPredictor NaiveTissueDrugMeanPredictor"
TREES="RandomForest GradientBoosting MultiViewXGBoost MultiViewLightGBM"

echo "train    : $TRAIN"
echo "test     : ${TESTS[*]}"
echo "mode     : $MODE"
echo "measure  : $COL  (--no_refitting, 양쪽 동일 축)"
echo "run id   : $RUN"
echo "output   : $OUT"
echo "log      : $LOG"
echo "  pass 1 : $NAIVE"
echo "  pass 2 : $TREES"
echo

# Two passes, naive first: drevalpy trains --models before --baselines, so a
# timeout in one call takes the floor with it and leaves tree rows with nothing
# to compare against. That cost 18 hours once; it does not get to happen twice.
run_pass() {   # run_pass <label> <model list>
    echo "  -- pass: $1  [$(date +%H:%M:%S)]"
    drevalpy \
        --run_id "$RUN" \
        --dataset_name "$TRAIN" \
        --test_mode "$MODE" \
        --measure "$COL" \
        --no_refitting \
        --cross_study_datasets "${TESTS[@]}" \
        --models $2 \
        --baselines NaiveMeanEffectsPredictor \
        --n_cv_splits 7 \
        --path_data "$DATA" \
        --path_out "$OUT" \
        2>&1 | tee -a "$LOG"
    return "${PIPESTATUS[0]}"
}

: > "$LOG"
run_pass "naive (floor)" "$NAIVE" \
    || { echo "FAILED: naive pass — $LOG"; exit 1; }
run_pass "trees" "$TREES" \
    || { echo "WARN: tree pass 실패/타임아웃 — pass 1 의 floor 는 남아 있다"; }

echo
echo "=== 산출물 ==="
find "$OUT" -maxdepth 5 -type d -name '*cross_study*' 2>/dev/null | head -10
du -sh "$OUT" 2>/dev/null

[ -x "$DRP_ROOT/scripts/notify.sh" ] && "$DRP_ROOT/scripts/notify.sh" ok \
    "cross-study 완료: $TRAIN/$MODE" \
    "테스트 ${TESTS[*]}
축 $COL
출력 $OUT" >/dev/null 2>&1 || true

echo
echo "집계: 16_crossstudy_report.py $OUT"
echo
cat <<'EOF'
How to read it:

 1. Two numbers per model: within-study (the test split of CTRPv2) and
    cross-study (GDSC2 / GDSC1 / CCLE). Report both. The within-study number
    alone is the thing IMPROVE showed to be misleading.
 2. The drop is the finding. A model that loses less going out of study is
    better even at a lower absolute score -- that is the claim worth making.
 3. NaiveMeanEffects also transfers, and it has no omics or SMILES to overfit.
    If the trees' cross-study score falls to the naive floor, the learned
    interaction did not survive the study change, which is itself the result.
 4. Per-drug and per-cell correlations separately, never pooled. CCLE's
    per-drug numbers rest on ~17 shared drugs: do not lean on them.
EOF
