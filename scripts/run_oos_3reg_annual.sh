#!/usr/bin/env bash

# Run in a detached screen session:
# cd /home/siyu/YieldCurve/Code_202608 && screen -dmS oos_3reg_annual bash scripts/run_oos_3reg_annual.sh

# Run from the project root in a detached screen session:
# screen -dmS oos_3reg_annual bash scripts/run_oos_3reg_annual.sh

set -u

# PROJECT_ROOT=/home/siyu/YieldCurve/Code_202608
PROJECT_ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
CONFIG_PATH="$PROJECT_ROOT/configs/experiments_oos_3reg.csv"
OUTPUT_ROOT="$PROJECT_ROOT/outputs/OOS_3reg/AnnualFits"
LOG_DIR="$PROJECT_ROOT/logs/OOS_3reg"
MAX_PARALLEL=2

cd "$PROJECT_ROOT" || exit 1
mkdir -p "$LOG_DIR"

BATCH_START=$(date +%s)
BATCH_LOG="$LOG_DIR/batch_$(date '+%Y%m%d_%H%M%S').log"

log_batch() {
    printf '[batch] %s %s\n' "$(date '+%Y-%m-%d %H:%M:%S %Z')" "$*" |
        tee -a "$BATCH_LOG"
}

mapfile -t RUN_IDS < <(tail -n +2 "$CONFIG_PATH" | cut -d, -f1)
TOTAL=${#RUN_IDS[@]}
RUNNING=0
COMPLETED=0
FAILED=0
declare -A RUN_BY_PID

report_progress() {
    local now elapsed percent rate eta
    now=$(date +%s)
    elapsed=$((now - BATCH_START))
    percent=$((100 * COMPLETED / TOTAL))
    rate=$(awk -v n="$COMPLETED" -v s="$elapsed" \
        'BEGIN { if (s > 0) printf "%.2f", n * 3600 / s; else print "NA" }')
    eta=$((COMPLETED > 0 ? elapsed * (TOTAL - COMPLETED) / COMPLETED : 0))
    log_batch "progress=$COMPLETED/$TOTAL (${percent}%) elapsed_seconds=$elapsed rate_per_hour=$rate eta_seconds=$eta"
}

wait_for_one() {
    local finished_pid status run_id

    if wait -n -p finished_pid; then
        status=0
    else
        status=$?
    fi

    run_id=${RUN_BY_PID[$finished_pid]}
    unset 'RUN_BY_PID[$finished_pid]'
    RUNNING=$((RUNNING - 1))
    COMPLETED=$((COMPLETED + 1))

    if ((status == 0)); then
        log_batch "completed run_id=$run_id"
    else
        FAILED=$((FAILED + 1))
        log_batch "failed run_id=$run_id status=$status"
    fi

    report_progress
}

log_batch "start total=$TOTAL max_parallel=$MAX_PARALLEL"

for RUN_ID in "${RUN_IDS[@]}"; do
    RUN_ROOT="$OUTPUT_ROOT/$RUN_ID"
    OUTER_LOG="$LOG_DIR/${RUN_ID}.outer.log"

    if [[ -f "$RUN_ROOT/STATUS_COMPLETE" ]]; then
        COMPLETED=$((COMPLETED + 1))
        log_batch "skip completed run_id=$RUN_ID"
        report_progress
        continue
    fi

    (
        RUN_START=$(date +%s)
        echo "[outer] start $(date '+%Y-%m-%d %H:%M:%S %Z')"
        echo "[outer] run_id=$RUN_ID"
        echo "[outer] config=$CONFIG_PATH"

        Rscript "$PROJECT_ROOT/code/run_experiment.R" \
            "$RUN_ID" \
            "$CONFIG_PATH"

        STATUS=$?
        RUN_END=$(date +%s)
        echo "[outer] status=$STATUS"
        echo "[outer] end $(date '+%Y-%m-%d %H:%M:%S %Z')"
        echo "[outer] elapsed_seconds=$((RUN_END - RUN_START))"
        exit "$STATUS"
    ) >> "$OUTER_LOG" 2>&1 &

    PID=$!
    RUN_BY_PID[$PID]=$RUN_ID
    RUNNING=$((RUNNING + 1))
    log_batch "launched run_id=$RUN_ID pid=$PID outer_log=$OUTER_LOG"

    if ((RUNNING >= MAX_PARALLEL)); then
        wait_for_one
    fi
done

while ((RUNNING > 0)); do
    wait_for_one
done

BATCH_END=$(date +%s)
log_batch "end completed=$COMPLETED failed=$FAILED elapsed_seconds=$((BATCH_END - BATCH_START))"

if ((FAILED > 0)); then
    exit 1
fi
