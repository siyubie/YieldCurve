#!/usr/bin/env bash

# Run from a screen session with:
# screen -dmS yields_only_3reg_seeds12 bash simulation_yields_only/scripts/run_3reg.sh

# cd /home/siyu/YieldCurve/Code_202608 || exit 1
PROJECT_ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$PROJECT_ROOT" || exit 1
mkdir -p simulation_yields_only/logs

run_seed() {
    seed="$1"
    log_path="simulation_yields_only/logs/run_simulation_mcmc${seed}.log"
    start_epoch=$(date +%s)

    printf '\n===== start %s | mcmc_seed=%s =====\n' \
        "$(date '+%Y-%m-%d %H:%M:%S %Z')" "$seed" >> "$log_path"

    MCMC_SEED="$seed" Rscript simulation_yields_only/code/run_simulation.R \
        >> "$log_path" 2>&1

    status=$?
    end_epoch=$(date +%s)
    elapsed=$((end_epoch - start_epoch))

    printf '===== end %s | mcmc_seed=%s | elapsed_seconds=%d | exit_status=%d =====\n' \
        "$(date '+%Y-%m-%d %H:%M:%S %Z')" \
        "$seed" "$elapsed" "$status" >> "$log_path"

    return "$status"
}

run_seed 1 &
pid1=$!

run_seed 2 &
pid2=$!

wait "$pid1"
status1=$?

wait "$pid2"
status2=$?

if [ "$status1" -ne 0 ] || [ "$status2" -ne 0 ]; then
    exit 1
fi
