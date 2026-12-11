#!/usr/bin/env bash
# Phase 0, step 2: the baseline table that every later claim is measured against.
#
# Runs the DrEval harness over all three application-aware splits with the naive
# mean-effects predictors included. Per DrEval (Nat Commun 2026), deep models
# barely beat NaiveMeanEffects and none beat a tuned tree ensemble -- so these
# numbers, not a published SOTA figure, are the bar to clear.
#
# Usage:
#   bash 02_baselines.sh                  # TOYv1 smoke test (minutes)
#   bash 02_baselines.sh GDSC2            # the real run
#   bash 02_baselines.sh GDSC2 LDO        # one split only

set -euo pipefail
# The harness lives in its own Python 3.12 env (see 00b_eval_env.sh);
# the torch venv is Python 3.14, where drevalpy cannot be installed.
source "${DRP_EVAL_ENV_SH:-${DRP_ROOT:-$HOME/drp}/env_eval.sh}"

DATASET="${1:-TOYv1}"
MODES="${2:-LPO LCO LDO}"
# drevalpy defaults to LN_IC50 (sd 2.55 on GDSC2). The design rule is AUC
# (sd 0.15), and Step C trains on AUC_curvecurator -- so without this the two
# sides measure different variables and their RMSEs cannot be compared at all.
# With refitting on (the default) drevalpy appends _curvecurator, giving
# AUC_curvecurator, exactly what 06_prepare_stepc_data.py uses.
MEASURE="${3:-AUC}"
# 4th argument onward: which models to run. "core" is the set that answers the
# only question this table exists for -- does a tuned tree beat the naive floor.
# "full" adds the linear and instance-based references, which cost real time at
# 270 features and are not the bar.
shift 3 2>/dev/null || shift $#
MODEL_SET="${*:-core}"

RUN="base_$(date +%Y%m%d_%H%M)"
OUT="$DRP_ROOT/results/$RUN"
mkdir -p "$OUT" "$DRP_ROOT/logs" "$DRP_ROOT/data/drevalpy"

# The floor, and the identities that check it. NaiveCellLineMean must come out
# identical to NaiveMeanEffects under LDO (an unseen drug has b_d = 0, so the
# prediction reduces to the cell-line mean) -- a free correctness check.
NAIVE="NaiveMeanEffectsPredictor NaiveDrugMeanPredictor NaiveCellLineMeanPredictor NaiveTissueDrugMeanPredictor"
# Tree ensembles: the actual competitor.
TREES="RandomForest GradientBoosting MultiViewXGBoost MultiViewLightGBM"
# Cheap linear / instance-based references. Not cheap at 270 features.
REFS="Lasso ElasticNet KNNRegressor NaiveTissueMeanPredictor"

case "$MODEL_SET" in
    core) HEAVY="$TREES" ;;
    full) HEAVY="$TREES $REFS" ;;
    *)    HEAVY="$MODEL_SET" ;;   # explicit list
esac

echo "dataset   : $DATASET"
echo "splits    : $MODES"
echo "measure   : $MEASURE  (refitting on -> ${MEASURE}_curvecurator)"
echo "model set : $MODEL_SET"
echo "  pass 1  : $NAIVE"
echo "  pass 2  : $HEAVY"
echo "run id    : $RUN"
echo "output    : $OUT"
echo

for MODE in $MODES; do
    LOG="$DRP_ROOT/logs/${RUN}_${DATASET}_${MODE}.log"
    echo "### $DATASET / $MODE  -> $LOG"
    # --cross_study_datasets is what turns this into the IMPROVE-style
    # generalisation test; harmless when the extra studies are absent.
    # Two passes, cheap first. drevalpy trains --models before --baselines, so
    # the previous single-call version lost the floor entirely when the tree
    # search hit the timeout: the table had four tree rows and nothing to
    # compare them against. Running the naive models as their own pass means a
    # timeout costs the expensive half, never the reference.
    run_pass() {   # run_pass <label> <model list>
        echo "  -- pass: $1"
        drevalpy \
            --run_id "$RUN" \
            --dataset_name "$DATASET" \
            --test_mode "$MODE" \
            --measure "$MEASURE" \
            --models $2 \
            --baselines NaiveMeanEffectsPredictor \
            --n_cv_splits 7 \
            --path_data "$DRP_ROOT/data/drevalpy" \
            --path_out "$OUT" \
            2>&1 | tee -a "$LOG"
        return "${PIPESTATUS[0]}"
    }

    : > "$LOG"
    run_pass "naive (floor)" "$NAIVE" \
        || { echo "FAILED on $MODE naive pass -- check $LOG"; exit 1; }
    run_pass "heavy" "$HEAVY" \
        || { echo "WARN: $MODE heavy pass failed or timed out -- floor from pass 1 is kept"; }
done

echo
echo "### HTML report"
# `drevalpy report` takes only --path_data and --result_path. The earlier call
# passed --run_id/--dataset_name/--path_out, none of which exist, and `|| true`
# swallowed the error for three weeks of runs. A secondary step must not kill
# the job, but its failure has to be visible, so it is reported as a WARN.
if drevalpy report --path_data "$DRP_ROOT/data/drevalpy" --result_path "$OUT" > "$LOG.report" 2>&1; then
    echo "report OK -> $OUT"
else
    echo "WARN: drevalpy report 실패 (집계는 04_summarize_baselines.py 가 따로 한다)"
    tail -5 "$LOG.report" | sed 's/^/    /'
    [ -x "$DRP_ROOT/scripts/notify.sh" ] && "$DRP_ROOT/scripts/notify.sh" warn \
        "drevalpy report 실패: $DATASET" "$(tail -5 "$LOG.report")" >/dev/null 2>&1 || true
fi
echo
echo "집계: 05_report.sh $DATASET  (또는 04_summarize_baselines.py <run_dir>)"
echo
cat <<'EOF'
How to read it -- in this order:

 1. Does any model beat NaiveMeanEffectsPredictor on LDO? That is the only
    interesting column. On LPO everything looks good and means nothing.
 2. Look at the critical difference diagram (Nemenyi). Models inside the same
    bar are statistically indistinguishable -- do not claim a win there.
 3. Check per-drug and per-cell-line correlation separately, never the pooled
    correlation: pooled values are inflated by between-drug variance
    (Simpson's paradox).
 4. Record the winning tree-ensemble score per split. That is the number
    03_train_meanfx.py has to beat.
EOF
