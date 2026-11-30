#!/usr/bin/env bash

# Run dgp_seed=1031,...,1050 with mcmc_seed=1 in batches of 3, 3, 3, 3, 3, 3, 2.
# Run from /home/siyu/YieldCurve/Code_202608:
# Run from the project root:
# screen -dmS yields_only_dgp1031_1050 bash simulation_yields_only/scripts/run_3reg_dgp1031_1050.sh

mkdir -p simulation_yields_only/logs

dgp_seeds=(1031 1032 1033 1034 1035 1036 1037 1038 1039 1040 1041 1042 1043 1044 1045 1046 1047 1048 1049 1050)
batch_sizes=(3 3 3 3 3 3 2)
total=${#dgp_seeds[@]}
active=0
completed=0
failed=0
batch_log="simulation_yields_only/logs/run_simulation_dgp1031_1050.log"
batch_start_epoch=$(date +%s)

run_dgp() {
    local dgp_seed="$1"
    local mcmc_seed=1
    local log_path="simulation_yields_only/logs/run_simulation_dgp${dgp_seed}_mcmc1.log"
    local start_epoch end_epoch elapsed status

    start_epoch=$(date +%s)
    printf '\n===== start %s | dgp_seed=%s | mcmc_seed=%s =====\n' "$(date '+%Y-%m-%d %H:%M:%S %Z')" "$dgp_seed" "$mcmc_seed" >> "$log_path"

    DGP_SEED="$dgp_seed" MCMC_SEED="$mcmc_seed" Rscript simulation_yields_only/code/run_simulation.R >> "$log_path" 2>&1

    status=$?
    end_epoch=$(date +%s)
    elapsed=$((end_epoch - start_epoch))
    printf '===== end %s | dgp_seed=%s | mcmc_seed=%s | elapsed_seconds=%d | exit_status=%d =====\n' "$(date '+%Y-%m-%d %H:%M:%S %Z')" "$dgp_seed" "$mcmc_seed" "$elapsed" "$status" >> "$log_path"
    return "$status"
}

log_progress() {
    local now elapsed percent rate eta
    now=$(date +%s)
    elapsed=$((now - batch_start_epoch))
    percent=$((100 * completed / total))
    rate=$(awk -v n="$completed" -v s="$elapsed" 'BEGIN {printf "%.2f", n * 3600 / s}')
    eta=$((elapsed * (total - completed) / completed))
    printf '[%s] completed=%d/%d; percent=%d%%; elapsed_seconds=%d; rate=%s jobs/hour; eta_seconds=%d\n' "$(date '+%Y-%m-%d %H:%M:%S %Z')" "$completed" "$total" "$percent" "$elapsed" "$rate" "$eta" >> "$batch_log"
}

wait_for_one() {
    if ! wait -n; then
        failed=1
    fi
    active=$((active - 1))
    completed=$((completed + 1))
    log_progress
}

printf '\n===== batch start %s | total=%d | batch_sizes=%s =====\n' "$(date '+%Y-%m-%d %H:%M:%S %Z')" "$total" "${batch_sizes[*]}" >> "$batch_log"

seed_index=0
for batch_size in "${batch_sizes[@]}"; do
    for ((i = 0; i < batch_size; i++)); do
        run_dgp "${dgp_seeds[$seed_index]}" &
        seed_index=$((seed_index + 1))
        active=$((active + 1))
    done

    while ((active > 0)); do
        wait_for_one
    done
done

batch_end_epoch=$(date +%s)
batch_elapsed=$((batch_end_epoch - batch_start_epoch))
printf '===== batch end %s | elapsed_seconds=%d | exit_status=%d =====\n' "$(date '+%Y-%m-%d %H:%M:%S %Z')" "$batch_elapsed" "$failed" >> "$batch_log"
exit "$failed"
