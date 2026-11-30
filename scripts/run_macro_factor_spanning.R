# Run: Rscript scripts/run_macro_factor_spanning.R
# Regress each macro variable on contemporaneous yield factors:
# single-regime factors for the full sample, and three-regime factors for each regime separately.

# project_root <- "/home/siyu/YieldCurve/Code_202608"
project_root <- getwd()
run_dir <- file.path(
    project_root, "outputs", "Revised2025_NoLag",
    "YieldsMacro_3reg_revised2025_nolag_seed1_cp13_23_min60_rho095"
)
single_run_dir <- file.path(
    project_root, "outputs", "Revised2025",
    "YieldsMacro_1reg_revised2025_seed1_cp13_23_min60_rho095"
)
output_file <- file.path(run_dir, "macro_factor_spanning.xlsx")
log_file <- file.path(run_dir, "macro_factor_spanning.log")
write_log <- !("--no-log" %in% commandArgs(trailingOnly = TRUE))
started <- Sys.time()
if (write_log) sink(log_file, split = TRUE)

finish_run <- function(status) {
    ended <- Sys.time()
    cat("\nStatus:", status, "\n")
    cat("End:", format(ended, "%Y-%m-%d %H:%M:%S %Z"), "\n")
    cat("Elapsed seconds:", sprintf("%.3f", as.numeric(
        difftime(ended, started, units = "secs")
    )), "\n")
    if (write_log) sink()
}
options(error = function() {
    cat("\nError:", geterrmessage())
    finish_run("FAILED")
    quit(save = "no", status = 1L, runLast = FALSE)
})

cat("Start:", format(started, "%Y-%m-%d %H:%M:%S %Z"), "\n")
cat("Input:", file.path(run_dir, "experiment_result.rds"), "\n")
if (write_log) cat("Log:", log_file, "\n")
library(openxlsx)

result <- readRDS(file.path(run_dir, "experiment_result.rds"))
p <- result$parameter_result$para_list
dates <- result$regime_output$month_membership$date
month_number <- as.integer(format(dates, "%Y")) * 12L +
    as.integer(format(dates, "%m"))
month_positions <- month_number - min(month_number) + 1L
n_months <- max(month_positions)

# Restore factor levels, following the existing yield-factor plotting code.
mu_yield <- do.call(
    rbind,
    lapply(p$regime_parameters, function(x) x$mu_mean[1:3])
)
factors <- p$hat_F[, 1:3, drop = FALSE] +
    mu_yield[p$ins_regime, , drop = FALSE]
colnames(factors) <- c("Level", "Slope", "Curvature")

macro <- read.csv(file.path(project_root, "Data", result$experiment$data_file))
macro_rows <- match(as.integer(format(dates, "%Y%m")), macro$date)
stopifnot(!anyNA(macro_rows))

regression_data <- data.frame(
    date = dates,
    regime = p$ins_regime,
    CU = macro$CUMFNS[macro_rows],
    FFR = macro$FEDFUNDS[macro_rows],
    INFL = macro$PCEPI_PC1[macro_rows],
    factors
)

single_result <- readRDS(file.path(single_run_dir, "experiment_result.rds"))
single_p <- single_result$parameter_result$para_list
single_dates <- single_result$regime_output$month_membership$date

# Restore single-regime yield-factor levels.
single_factors <- sweep(
    single_p$hat_F[, 1:3, drop = FALSE],
    2,
    single_p$regime_parameters[[1]]$mu_mean[1:3],
    "+"
)
colnames(single_factors) <- c("Level", "Slope", "Curvature")

# Align single-regime factors with the existing regression dates.
single_rows <- match(dates, single_dates)
single_data <- regression_data
single_data[, c("Level", "Slope", "Curvature")] <-
    single_factors[single_rows, , drop = FALSE]

samples <- list(
    "Single regime (full sample)" = seq_len(nrow(single_data)),
    "R1" = which(regression_data$regime == 1L),
    "R2" = which(regression_data$regime == 2L),
    "R3" = which(regression_data$regime == 3L)
)
nw_lags <- vapply(samples, function(rows) {
    floor(4 * (length(rows) / 100)^(2 / 9))
}, numeric(1))
nw_note <- paste0(
    "Newey-West t-statistics in parentheses; calendar-month lags (1)-(4): ",
    paste(nw_lags, collapse = ", "), "."
)

# Bartlett Newey-West covariance on the original calendar-month grid.
# No prewhitening or finite-sample adjustment.
nw_tstat <- function(fit, month_positions, n_months) {
    X <- model.matrix(fit)
    lag <- floor(4 * (nobs(fit) / 100)^(2 / 9))
    G <- matrix(0, nrow = n_months, ncol = ncol(X))
    G[month_positions, ] <- X * residuals(fit)

    S <- crossprod(G)
    for (h in seq_len(lag)) {
        rows <- seq.int(h + 1L, n_months)
        C <- crossprod(
            G[rows, , drop = FALSE],
            G[rows - h, , drop = FALSE]
        )
        S <- S + (1 - h / (lag + 1)) * (C + t(C))
    }

    B <- solve(crossprod(X))
    V <- B %*% S %*% B
    coef(fit) / sqrt(diag(V))
}

# Coefficient rows alternate with parenthesized Newey-West t-statistics.
format_regression <- function(
    fit, sample_label,
    regressor_names = c("Level", "Slope", "Curvature"),
    sample_rows
) {
    s <- summary(fit)
    coefficients <- s$coefficients[
        c(regressor_names, "(Intercept)"), , drop = FALSE
    ]
    t_statistics <- nw_tstat(
        fit, month_positions[sample_rows], n_months
    )[rownames(coefficients)]
    coefficient_rows <- rbind(
        sprintf("%.3f", coefficients[, "Estimate"]),
        sprintf("(%.3f)", t_statistics)
    )
    c(
        sample_label, as.vector(coefficient_rows), "",
        as.character(nobs(fit)),
        sprintf("%.3f", s$r.squared),
        sprintf("%.3f", s$adj.r.squared),
        sprintf("%.3f", s$sigma)
    )
}

wb <- createWorkbook()
title_style <- createStyle(fontName = "Arial", fontSize = 12, textDecoration = "bold")
header_style <- createStyle(textDecoration = "bold", border = "bottom")
number_style <- createStyle(halign = "center")
bottom_style <- createStyle(border = "bottom")
note_style <- createStyle(fontSize = 10)

for (macro_name in c("CU", "FFR", "INFL")) {
    formula <- reformulate(c("Level", "Slope", "Curvature"), response = macro_name)
    table <- data.frame(
        VARIABLES = c(
            "Sample", "Level", "", "Slope", "", "Curvature", "",
            "Constant", "", "", "Observations", "R-squared",
            "Adjusted R-squared", "Residual SD"
        ),
        stringsAsFactors = FALSE
    )
    for (i in seq_along(samples)) {
        fit_data <- if (i == 1L) {
            single_data
        } else {
            regression_data[samples[[i]], , drop = FALSE]
        }

        fit <- lm(
            formula,
            data = fit_data,
            na.action = na.fail
        )
        table[[paste0("(", i, ")")]] <- format_regression(
            fit, names(samples)[i], sample_rows = samples[[i]]
        )
    }

    addWorksheet(wb, macro_name, gridLines = FALSE)
    writeData(wb, macro_name, paste("Dependent variable:", macro_name), startRow = 1)
    mergeCells(wb, macro_name, cols = 1:5, rows = 1)
    addStyle(wb, macro_name, title_style, rows = 1, cols = 1)
    writeData(wb, macro_name, table, startRow = 3)
    addStyle(wb, macro_name, header_style, rows = 3, cols = 1:5)
    addStyle(wb, macro_name, number_style, rows = 4:17, cols = 2:5, gridExpand = TRUE)
    addStyle(wb, macro_name, bottom_style, rows = 17, cols = 1:5, stack = TRUE)
    writeData(
        wb, macro_name, nw_note,
        startRow = 19
    )
    mergeCells(wb, macro_name, cols = 1:5, rows = 19)
    addStyle(wb, macro_name, note_style, rows = 19, cols = 1)
    setColWidths(wb, macro_name, cols = 1, widths = 24)
    setColWidths(wb, macro_name, cols = 2:5, widths = 18)

    cat("\nDependent variable:", macro_name, "\n")
    print(table, row.names = FALSE)
}

# Three yield PCs, estimated once over the full sample.
yield_columns <- grep("^X[0-9]+\\.m$", names(macro), value = TRUE)
yield_matrix <- as.matrix(macro[macro_rows, yield_columns])

yield_pca <- prcomp(
    yield_matrix, center = TRUE, scale. = FALSE, rank. = 3
)
yield_pcs <- yield_pca$x[, 1:3, drop = FALSE]
colnames(yield_pcs) <- c("PC1", "PC2", "PC3")

pc_data <- cbind(
    regression_data[, c("date", "regime", "CU", "FFR", "INFL")],
    yield_pcs
)

pc_samples <- samples
names(pc_samples)[1] <- "Pooled full sample"

for (macro_name in c("CU", "FFR", "INFL")) {
    pc_formula <- reformulate(
        c("PC1", "PC2", "PC3"), response = macro_name
    )
    pc_table <- data.frame(
        VARIABLES = c(
            "Sample", "PC1", "", "PC2", "", "PC3", "",
            "Constant", "", "", "Observations", "R-squared",
            "Adjusted R-squared", "Residual SD"
        )
    )

    for (i in seq_along(pc_samples)) {
        fit <- lm(
            pc_formula,
            data = pc_data[pc_samples[[i]], , drop = FALSE],
            na.action = na.fail
        )
        pc_table[[paste0("(", i, ")")]] <- format_regression(
            fit, names(pc_samples)[i],
            regressor_names = c("PC1", "PC2", "PC3"),
            sample_rows = pc_samples[[i]]
        )
    }

    sheet <- paste0(macro_name, "_PCs")
    addWorksheet(wb, sheet, gridLines = FALSE)
    writeData(wb, sheet, paste("Dependent variable:", macro_name), startRow = 1)
    writeData(wb, sheet, pc_table, startRow = 3)
    addStyle(wb, sheet, title_style, rows = 1, cols = 1)
    addStyle(wb, sheet, header_style, rows = 3, cols = 1:5)
    writeData(
        wb, sheet, nw_note,
        startRow = 19
    )
    setColWidths(wb, sheet, cols = 1:5, widths = 24)

    cat("\nYield PCs; Dependent variable:", macro_name, "\n")
    print(pc_table, row.names = FALSE)
}

saveWorkbook(wb, output_file, overwrite = TRUE)
cat("\nSaved:", output_file, "\n")
finish_run("COMPLETE")
