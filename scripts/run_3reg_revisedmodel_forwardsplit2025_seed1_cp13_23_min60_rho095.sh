#!/usr/bin/env bash

# Run in a detached screen session:
# cd /home/siyu/YieldCurve/Code_202608 && screen -dmS revisedmodel_forwardsplit2025_3reg scripts/run_3reg_revisedmodel_forwardsplit2025_seed1_cp13_23_min60_rho095.sh

# Run from the project root in a detached screen session:
# screen -dmS revisedmodel_forwardsplit2025_3reg bash scripts/run_3reg_revisedmodel_forwardsplit2025_seed1_cp13_23_min60_rho095.sh

set -u

# PROJECT_ROOT=/home/siyu/YieldCurve/Code_202608
PROJECT_ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
RUN_ID=YieldsMacro_3reg_revisedmodel_forwardsplit2025_seed1_cp13_23_min60_rho095
CONFIG_PATH="$PROJECT_ROOT/configs/experiments_revisedmodel_forwardsplit2025.csv"
OUTER_LOG="$PROJECT_ROOT/logs/run_3reg_revisedmodel_forwardsplit2025_seed1_cp13_23_min60_rho095.outer.log"

cd "$PROJECT_ROOT" || exit 1
mkdir -p "$PROJECT_ROOT/logs"
touch "$OUTER_LOG"

START_EPOCH=$(date +%s)
echo "[outer] start $(date '+%Y-%m-%d %H:%M:%S %Z')" >> "$OUTER_LOG"
echo "[outer] run_id=$RUN_ID" >> "$OUTER_LOG"
echo "[outer] project_root=$PROJECT_ROOT" >> "$OUTER_LOG"
echo "[outer] config=$CONFIG_PATH" >> "$OUTER_LOG"

Rscript "$PROJECT_ROOT/code/run_experiment.R" \
  "$RUN_ID" \
  "$CONFIG_PATH" \
  >> "$OUTER_LOG" 2>&1

STATUS=$?
END_EPOCH=$(date +%s)
ELAPSED_SECONDS=$((END_EPOCH - START_EPOCH))

echo "[outer] status=$STATUS" >> "$OUTER_LOG"
echo "[outer] end $(date '+%Y-%m-%d %H:%M:%S %Z')" >> "$OUTER_LOG"
echo "[outer] elapsed_seconds=$ELAPSED_SECONDS" >> "$OUTER_LOG"

exit "$STATUS"
