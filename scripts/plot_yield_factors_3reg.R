# yield latent factor plot
# result_file <- "/home/siyu/YieldCurve/Code_202608/outputs/main_results/YieldsMacro_3reg_seed1_cp13_23_min60_rho095/experiment_result.rds"
# output_file <- "/home/siyu/YieldCurve/Code_202608/outputs/main_results/YieldsMacro_3reg_seed1_cp13_23_min60_rho095/Onetree_paraMCMCsample/RegimeOutputs/yield_factors_3reg_197108_202512.pdf"

# result_file <- "/home/siyu/YieldCurve/Code_202608/outputs/Revised2025/YieldsMacro_3reg_revised2025_seed1_cp13_23_min60_rho095/experiment_result.rds"
# output_file <- "/home/siyu/YieldCurve/Code_202608/outputs/Revised2025/YieldsMacro_3reg_revised2025_seed1_cp13_23_min60_rho095/Onetree_paraMCMCsample/RegimeOutputs/yield_factors_3reg_197108_202512.pdf"

# result_file <- "/home/siyu/YieldCurve/Code_202608/outputs/Revised2025_NoLag/YieldsMacro_3reg_revised2025_nolag_seed1_cp13_23_min60_rho095/experiment_result.rds"
# output_file <- "/home/siyu/YieldCurve/Code_202608/outputs/Revised2025_NoLag/YieldsMacro_3reg_revised2025_nolag_seed1_cp13_23_min60_rho095/Onetree_paraMCMCsample/RegimeOutputs/yield_factors_3reg_197108_202512.pdf"

# result_file <- "/home/siyu/YieldCurve/Code_202608/outputs/Revised2025_NoLag_CutpointRobustness/YieldsMacro_3reg_revised2025_nolag_seed1_cp10to90by10_min60_rho095/experiment_result.rds"
# output_file <- "/home/siyu/YieldCurve/Code_202608/outputs/Revised2025_NoLag_CutpointRobustness/YieldsMacro_3reg_revised2025_nolag_seed1_cp10to90by10_min60_rho095/Onetree_paraMCMCsample/RegimeOutputs/yield_factors_3reg_197108_202512.pdf"

project_root <- getwd()

# run_dir <- file.path(
#     project_root, "outputs", "Revised2025_NoLag",
#     "YieldsMacro_3reg_revised2025_nolag_seed1_cp13_23_min60_rho095"
# )

run_dir <- file.path(
    project_root, "outputs", "Revised2025_NoLag_CutpointRobustness",
    "YieldsMacro_3reg_revised2025_nolag_seed1_cp10to90by10_min60_rho095"
)

result_file <- file.path(run_dir, "experiment_result.rds")
output_file <- file.path(
    run_dir, "Onetree_paraMCMCsample", "RegimeOutputs",
    "yield_factors_3reg_197108_202512.pdf"
)

result <- readRDS(result_file)
paralist <- result$parameter_result$para_list
hat_F <- paralist$hat_F
regime <- paralist$ins_regime
date <- as.Date(result$regime_output$month_membership$date)

factor <- hat_F[, 1:3, drop = FALSE]
for (t in 1:nrow(factor)) {
    factor[t, ] <- factor[t, ] +
        paralist$regime_parameters[[regime[t]]]$mu_mean[1:3]
}

# Use the model's saved regime numbers directly. The colors do not follow
# the left-to-right order of the leaves in the tree diagram.
regime_colors <- c(
    "1" = "gray55",
    "2" = "gray80",
    "3" = "white"
)

factor_colors <- c("#0aa344", "#dc3023", "#177cb0")
factor_labels <- c("Level", "Slope", "Curvature")

ylim_max <- max(factor) + 2
ylim_min <- min(factor) - 1

date_end <- c(
    date[-1],
    seq(from = tail(date, 1), by = "month", length.out = 2)[2]
)

pdf(output_file, width = 8, height = 3.8, colormodel = "srgb")
par(mar = c(2, 2, 1, 2) + 0.1)

plot(
    date,
    factor[, 1],
    type = "n",
    xlim = c(date[1], tail(date_end, 1)),
    ylim = c(ylim_min, ylim_max),
    xlab = "",
    ylab = ""
)

for (i in seq_along(date)) {
    rect(
        xleft = date[i],
        ybottom = ylim_min,
        xright = date_end[i],
        ytop = ylim_max,
        col = regime_colors[as.character(regime[i])],
        border = NA
    )
}

for (i in 1:3) {
    lines(date, factor[, i], col = factor_colors[i], lwd = 1.5)
}

box()
legend(
    "topright",
    legend = factor_labels,
    col = factor_colors,
    lwd = 1.5,
    cex = 0.8
)

dev.off()


# actual and fitted yield curves
tau <- result$experiment$tau
hat.y <- result$parameter_result$fitted_y_onetree[, 1:13]

# data_file <- file.path(
#     result$experiment$project_path,
#     "Data",
#     result$experiment$data_file
# )
data_file <- file.path(
    project_root, "Data", result$experiment$data_file
)
yields_date <- read.csv(data_file)
colnames(yields_date) <- gsub("^X(\\d+)\\.m$", "\\1m", colnames(yields_date))
yields_date <- yields_date[
    yields_date$date >= result$experiment$ym_start &
        yields_date$date <= result$experiment$ym_end,
]

# average actual yields
yields_nodate <- yields_date[, -1]
yields_nodate <- yields_nodate[, 1:13]
ave_actual_yields <- colMeans(yields_nodate)

# average fitted yields
ave_yields <- colMeans(hat.y)

# regime
regime1 <- which(regime == 1)
regime2 <- which(regime == 2)
regime3 <- which(regime == 3)

ave_actual_yields_regime1 <- colMeans(yields_nodate[regime1, ])
ave_actual_yields_regime2 <- colMeans(yields_nodate[regime2, ])
ave_actual_yields_regime3 <- colMeans(yields_nodate[regime3, ])
ave_yields_regime1 <- colMeans(hat.y[regime1, ])
ave_yields_regime2 <- colMeans(hat.y[regime2, ])
ave_yields_regime3 <- colMeans(hat.y[regime3, ])

yields_list <- list(
    ave_actual_yields,
    ave_actual_yields_regime1,
    ave_actual_yields_regime2,
    ave_actual_yields_regime3,
    ave_yields,
    ave_yields_regime1,
    ave_yields_regime2,
    ave_yields_regime3
)

mycolor <- c("#E64B35", "#4DBBD5", "#00A087", "#3C5488")
curve_output_file <- file.path(
    dirname(result_file),
    "Onetree_paraMCMCsample",
    "RegimeOutputs",
    "actual_fitted_yield_curves_3reg_197108_202512.pdf"
)

pdf(curve_output_file, width = 7.5, height = 6, colormodel = "srgb")
par(mar = c(5, 4, 1, 2) + 0.1)

plot(yields_list[[1]] ~ tau, pch = 0, col = mycolor[1], ylim = c(2, 7),
     xlab = "Maturity", ylab = "Yield (Percent)", lwd = 2)
lines(tau, yields_list[[1]], col = mycolor[1], lty = 1, lwd = 2)
lines(tau, yields_list[[2]], col = mycolor[2], lty = 1, lwd = 2)
lines(tau, yields_list[[3]], col = mycolor[3], lty = 1, lwd = 2)
lines(tau, yields_list[[4]], col = mycolor[4], lty = 1, lwd = 2)
lines(tau, yields_list[[5]], col = mycolor[1], lty = 3, lwd = 2)
lines(tau, yields_list[[6]], col = mycolor[2], lty = 3, lwd = 2)
lines(tau, yields_list[[7]], col = mycolor[3], lty = 3, lwd = 2)
lines(tau, yields_list[[8]], col = mycolor[4], lty = 3, lwd = 2)

points(tau, yields_list[[2]], pch = 0, col = mycolor[2], cex = 1)
points(tau, yields_list[[3]], pch = 0, col = mycolor[3], cex = 1)
points(tau, yields_list[[4]], pch = 0, col = mycolor[4], cex = 1)
points(tau, yields_list[[5]], pch = 4, col = mycolor[1], cex = 1)
points(tau, yields_list[[6]], pch = 4, col = mycolor[2], cex = 1)
points(tau, yields_list[[7]], pch = 4, col = mycolor[3], cex = 1)
points(tau, yields_list[[8]], pch = 4, col = mycolor[4], cex = 1)

legend(
    "bottomright",
    c(
        "All actual", "All fitted",
        "Regime 1 actual", "Regime 1 fitted",
        "Regime 2 actual", "Regime 2 fitted",
        "Regime 3 actual", "Regime 3 fitted"
    ),
    lwd = 2,
    col = c(
        mycolor[1], mycolor[1], mycolor[2], mycolor[2],
        mycolor[3], mycolor[3], mycolor[4], mycolor[4]
    ),
    pch = c(0, 4, 0, 4, 0, 4, 0, 4),
    lty = c(1, 3, 1, 3, 1, 3, 1, 3),
    cex = 0.8
)

dev.off()
