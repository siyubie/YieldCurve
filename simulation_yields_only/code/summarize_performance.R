# Summarize parameter recovery conditional on recovering the complete true tree.
# Each simulation contributes one posterior mean per parameter element.
# Across successful simulations, report mean estimate, bias, empirical SD and RMSE.
# A, H, mu, diagonal Q and lambda all use the same successful simulations.
# Run in the background with screen:
# screen -dmS summarize_50 bash -lc 'cd /home/siyu/YieldCurve/Code_202608 && Rscript simulation_yields_only/code/summarize_performance.R > simulation_yields_only/logs/summarize_performance_50rep.log 2>&1'

# Run from the project root:
# screen -dmS summarize_50 bash -c 'Rscript simulation_yields_only/code/summarize_performance.R > simulation_yields_only/logs/summarize_performance_50rep.log 2>&1'

dgp_seeds <- 1001:1050
mcmc_seed <- 1L

configs <- read.csv("simulation_yields_only/configs/simulation_3reg.csv", stringsAsFactors = FALSE)
configs <- configs[configs$dgp_seed %in% dgp_seeds & configs$mcmc_seed == mcmc_seed, ]
configs <- configs[order(configs$dgp_seed), ]
dgp <- read.csv(file.path(configs$project_path[1], configs$dgp_parameter_file[1]), stringsAsFactors = FALSE)
truth <- dgp[dgp$parameter %in% c("A", "H", "mu", "lambda") |
                 (dgp$parameter == "Q" & dgp$row == dgp$col), ]
truth <- truth[order(match(truth$parameter, c("A", "H", "mu", "Q", "lambda")),
                     truth$regime, truth$row, truth$col), ]
names(truth)[names(truth) == "value"] <- "true_value"

correct <- logical(nrow(configs))
estimate_matrix <- matrix(
    NA_real_,
    nrow = nrow(configs),
    ncol = nrow(truth)
)
for (i in seq_len(nrow(configs))) {
    config <- configs[i, ]
    run_root <- file.path(config$project_path, config$output_subdir, config$output_tag)
    splits <- read.csv(file.path(run_root, "selected_splits.csv"), stringsAsFactors = FALSE)
    splits <- splits[order(splits$split_order), ]
    correct[i] <- nrow(splits) == 2L && all(splits$split_order == 1:2) &&
        all(splits$var == c(config$true_split1_var, config$true_split2_var)) &&
        all(splits$parent_node == c(config$true_split1_parent_node, config$true_split2_parent_node)) &&
        all(abs(splits$cut - c(config$true_split1_cut, config$true_split2_cut)) < 1e-10)
    if (!correct[i]) next

    parameters <- readRDS(file.path(run_root, "Onetree_paraMCMCsample", "RData", "parameter_result.rds"))$para_list
    estimates <- numeric(nrow(truth))
    for (r in 1:3) {
        for (parameter in c("A", "H", "mu")) {
            indices <- which(truth$parameter == parameter & truth$regime == r)
            values <- parameters$regime_parameters[[r]][[paste0(parameter, "_mean")]]
            values <- matrix(values, nrow = 3)
            estimates[indices] <- values[cbind(truth$row[indices], truth$col[indices])]
        }
    }
    indices <- which(truth$parameter == "Q")
    estimates[indices] <- parameters$shared_parameters$Q_mean[cbind(truth$row[indices], truth$col[indices])]
    estimates[truth$parameter == "lambda"] <- parameters$shared_parameters$lambda_mean
    estimate_matrix[i, ] <- estimates
}

n_correct <- sum(correct)
if (n_correct == 0L) stop("No simulation recovered the complete true tree")
correct_estimates <- estimate_matrix[correct, , drop = FALSE]

performance <- truth
performance$mean_estimate <- colMeans(correct_estimates)
performance$bias <- performance$mean_estimate - performance$true_value
performance$empirical_sd <- apply(correct_estimates, 2L, stats::sd)
estimation_errors <- sweep(
    correct_estimates,
    2L,
    performance$true_value,
    FUN = "-"
)
performance$rmse <- sqrt(colMeans(estimation_errors^2))
performance$n_replications <- n_correct
output_file <- file.path(configs$project_path[1], configs$output_subdir[1],
                         paste0("simulation_performance_", length(dgp_seeds), "rep.csv"))
write.csv(performance, output_file, row.names = FALSE, na = "")

cat(sprintf("Complete true tree recovered: %d/%d (%.1f%%)\n", sum(correct), nrow(configs), 100 * mean(correct)))
cat("Seeds without complete tree recovery:", paste(configs$dgp_seed[!correct], collapse = ", "), "\n")
cat("All parameter summaries use", n_correct, "simulations with correct trees.\n")
cat("Performance saved:", output_file, "\n")
