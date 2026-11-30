library(ggplot2)

# run_dir <- "/home/siyu/YieldCurve/Code_202608/outputs/Revised2025_NoLag/YieldsMacro_3reg_revised2025_nolag_seed1_cp13_23_min60_rho095"

project_root <- getwd()

run_dir <- file.path(
    project_root, "outputs", "Revised2025_NoLag",
    "YieldsMacro_3reg_revised2025_nolag_seed1_cp13_23_min60_rho095"
)
mcmc_file <- file.path(run_dir, "Onetree_paraMCMCsample/RData/paras_MCMCsample.RData")
output_dir <- file.path(run_dir, "Onetree_paraMCMCsample/RegimeComparison")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

load(mcmc_file)
draws <- hat.paras$draws
factor_names <- c("Level", "Slope", "Curvature", "Output", "FEDFUNDS", "Inflation")
regime_names <- paste("Regime", 1:3)
parameter_names <- c(paste0("A", 1:6, 1:6), paste0("H", 1:6, 1:6))

A <- array(NA_real_, c(length(draws), 3, 6), dimnames = list(NULL, regime_names, parameter_names[1:6]))
H <- array(NA_real_, c(length(draws), 3, 6), dimnames = list(NULL, regime_names, parameter_names[7:12]))
for (m in seq_along(draws)) {
    for (r in 1:3) {
        A[m, r, ] <- diag(draws[[m]]$Alist[[r]])
        H[m, r, ] <- diag(draws[[m]]$Hlist[[r]])
    }
}

to_long <- function(values, matrix_name) {
    data <- as.data.frame.table(values, responseName = "value", stringsAsFactors = FALSE)
    names(data) <- c("draw", "regime", "parameter", "value")
    data$matrix <- matrix_name
    data$factor <- factor_names[match(data$parameter, paste0(matrix_name, 1:6, 1:6))]
    data[, c("matrix", "parameter", "factor", "regime", "draw", "value")]
}

posterior <- rbind(to_long(A, "A"), to_long(H, "H"))
posterior$parameter <- factor(posterior$parameter, levels = parameter_names)
posterior$regime <- factor(posterior$regime, levels = regime_names)

colors <- c("Regime 1" = "#E98B7B", "Regime 2" = "#78A9D1", "Regime 3" = "#9A86B8")
density_plot <- ggplot(posterior, aes(value, fill = regime, color = regime)) +
    geom_density(alpha = 0.45, linewidth = 0.35) +
    facet_wrap(~parameter, scales = "free", ncol = 3) +
    scale_fill_manual(values = colors) + scale_color_manual(values = colors) +
    labs(x = NULL, y = NULL, fill = NULL, color = NULL) +
    theme_bw() + theme(panel.grid = element_blank(), legend.position = "bottom")
ggsave(file.path(output_dir, "parameter_posterior_densities.pdf"), density_plot, width = 10, height = 11)

regime_pairs <- list(c(1, 2), c(1, 3), c(2, 3))
comparison_rows <- list()
row <- 1
for (matrix_name in c("A", "H")) {
    values <- get(matrix_name)
    for (i in 1:6) {
        for (pair in regime_pairs) {
            difference <- values[, pair[1], i] - values[, pair[2], i]
            comparison_rows[[row]] <- data.frame(
                matrix = matrix_name, parameter = paste0(matrix_name, i, i), factor = factor_names[i],
                comparison = paste0("Regime ", pair[1], " - Regime ", pair[2]),
                mean_difference = mean(difference), sd_difference = sd(difference),
                difference_ratio = mean(difference) / sd(difference),
                q025 = unname(quantile(difference, 0.025)), q975 = unname(quantile(difference, 0.975)),
                prob_gt_zero = mean(difference > 0)
            )
            row <- row + 1
        }
    }
}

comparisons <- do.call(rbind, comparison_rows)
comparisons$parameter <- factor(comparisons$parameter, levels = parameter_names)
comparisons$comparison <- factor(comparisons$comparison, levels = c("Regime 1 - Regime 2", "Regime 1 - Regime 3", "Regime 2 - Regime 3"))
write.csv(comparisons, file.path(output_dir, "pairwise_regime_comparisons.csv"), row.names = FALSE)

interval_plot <- ggplot(comparisons, aes(parameter, mean_difference, color = comparison)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
    geom_pointrange(aes(ymin = q025, ymax = q975), position = position_dodge(width = 0.6)) +
    facet_wrap(~matrix, ncol = 2, scales = "free") + coord_flip() +
    labs(x = NULL, y = NULL, color = NULL) +
    theme_bw() + theme(panel.grid.minor = element_blank(), legend.position = "bottom")
ggsave(file.path(output_dir, "pairwise_difference_intervals.pdf"), interval_plot, width = 11, height = 5)
