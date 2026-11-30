# Run: Rscript scripts/run_return_based_spanning.R
# rx_(t+1)^(n): one-year excess log return predicted by variables at purchase month t.

# Rscript /home/siyu/YieldCurve/Code_202608/scripts/run_return_based_spanning.R 2>&1 | tee /home/siyu/YieldCurve/Code_202608/outputs/Revised2025_NoLag/YieldsMacro_3reg_revised2025_nolag_seed1_cp13_23_min60_rho095/return_based_spanning.log
# Rscript scripts/run_return_based_spanning.R 2>&1 | tee outputs/Revised2025_NoLag/YieldsMacro_3reg_revised2025_nolag_seed1_cp13_23_min60_rho095/return_based_spanning.log

library(openxlsx)

# project_root <- "/home/siyu/YieldCurve/Code_202608"
project_root <- getwd()
run_dir <- file.path(
    project_root, "outputs", "Revised2025_NoLag",
    "YieldsMacro_3reg_revised2025_nolag_seed1_cp13_23_min60_rho095"
)
return_file <- file.path(project_root, "Data", "BondExcessReturns_197108_202412.csv")
macro_file <- file.path(project_root, "Data", "MacroYields_197108_202512.csv")
result_file <- file.path(run_dir, "experiment_result.rds")
output_file <- file.path(run_dir, "return_based_spanning.xlsx")
maturities <- 2:10
nw_lag <- 18L
pcs <- c("PC1", "PC2", "PC3")
macro_names <- c("CU", "INFL", "FFR")
model_macros <- list(
    character(0), "CU", "INFL", "FFR", c("CU", "INFL"), macro_names
)
model_labels <- c("(1) PCs", "(2) +CU", "(3) +INFL", "(4) +FFR",
                  "(5) +CU+INFL", "(6) +CU+INFL+FFR")

args <- commandArgs(trailingOnly = TRUE)
write_output <- !("--no-save" %in% args)
cat("Returns:", return_file, "\nYields/macro:", macro_file,
    "\nRegimes:", result_file, "\nCalendar-month NW lag:", nw_lag, "\n")

# Align by purchase month, then estimate one common set of yield PCs.
returns <- read.csv(return_file)
macro <- read.csv(macro_file, check.names = FALSE)
names(macro) <- gsub(" ", "", names(macro), fixed = TRUE)
membership <- readRDS(result_file)$regime_output$month_membership
macro_rows <- match(returns$date_start, macro$date)
regime_rows <- match(returns$date_start, as.integer(format(membership$date, "%Y%m")))
stopifnot(!anyNA(macro_rows), !anyNA(regime_rows))

yield_columns <- paste0(c(3, 6, 9, 12, seq(24, 120, 12)), "m")
yield_matrix <- as.matrix(macro[macro_rows, yield_columns])
yield_pca <- prcomp(yield_matrix, center = TRUE, scale. = FALSE, rank. = 3)
yield_pcs <- yield_pca$x[, 1:3, drop = FALSE]
colnames(yield_pcs) <- pcs
dates <- as.Date(paste0(returns$date_start, "01"), format = "%Y%m%d")
month_number <- as.integer(format(dates, "%Y")) * 12L + as.integer(format(dates, "%m"))
month_positions <- month_number - min(month_number) + 1L
n_months <- max(month_positions)

regression_data <- data.frame(
    date = dates, regime = membership$regime[regime_rows],
    CU = macro$CUMFNS[macro_rows], INFL = macro$PCEPI_PC1[macro_rows],
    FFR = macro$FEDFUNDS[macro_rows], yield_pcs,
    returns[, paste0("rx_", maturities, "y"), drop = FALSE]
)
regression_data$rx_avg_2_5y <- rowMeans(returns[, paste0("rx_", 2:5, "y")])
regression_data$rx_avg_2_10y <- rowMeans(returns[, paste0("rx_", 2:10, "y")])
responses <- c(paste0("rx_", maturities, "y"), "rx_avg_2_5y", "rx_avg_2_10y")
samples <- c(
    list(FullSample = seq_len(nrow(regression_data))),
    setNames(lapply(1:3, function(g) which(regression_data$regime == g)), paste0("R", 1:3))
)
cat("\nSample:", format(min(dates), "%Y-%m"), "to", format(max(dates), "%Y-%m"), "\n")
print(vapply(samples, length, integer(1)))

# Bartlett HAC on the full calendar; absent months contribute zero scores.
hac_meat <- function(G, lag = nw_lag) {
    S <- crossprod(G)
    for (h in seq_len(lag)) {
        rows <- seq.int(h + 1L, nrow(G))
        C <- crossprod(G[rows, , drop = FALSE], G[rows - h, , drop = FALSE])
        S <- S + (1 - h / (lag + 1)) * (C + t(C))
    }
    S
}

calendar_hac <- function(fit, positions) {
    X <- model.matrix(fit)
    G <- matrix(0, n_months, ncol(X), dimnames = list(NULL, colnames(X)))
    G[positions, ] <- X * residuals(fit)
    B <- solve(crossprod(X))
    list(covariance = B %*% hac_meat(G) %*% B, scores = G, bread = B)
}

wald_test <- function(coefficients, covariance, restriction) {
    difference <- drop(restriction %*% coefficients)
    variance <- restriction %*% covariance %*% t(restriction)
    statistic <- drop(crossprod(difference, solve(variance, difference)))
    df <- nrow(restriction)
    data.frame(Statistic_type = "Wald chi-square", Statistic = statistic,
               df = df, p_value = pchisq(statistic, df, lower.tail = FALSE))
}

# Separate OLS fits; normal/chi-square inference conditional on selected regimes.
fit_model <- function(response, rows, included) {
    fit <- lm(reformulate(c(pcs, included), response),
              data = regression_data[rows, ], na.action = na.fail)
    hac <- calendar_hac(fit, month_positions[rows])
    statistic <- coef(fit) / sqrt(diag(hac$covariance))
    c(list(fit = fit, coefficients = coef(fit), statistics = statistic,
           p_values = 2 * pnorm(-abs(statistic)), summary = summary(fit)), hac)
}

model_tests <- function(result, response, sample, model) {
    included <- model_macros[[model]]
    if (length(included) < 2L) return(NULL)

    R <- diag(length(result$coefficients))[
        match(included, names(result$coefficients)), , drop = FALSE
    ]

    cbind(
        Return = response, Sample = sample, Model = model_labels[model],
        Test = paste0(paste(included, collapse = " = "), " = 0"),
        wald_test(result$coefficients, result$covariance, R)
    )
}

regime_tests <- function(fits, response) {
    regime_fits <- lapply(fits[paste0("R", 1:3)], function(models) models[[6]])
    coefficients <- unlist(lapply(regime_fits, function(x) x$coefficients[macro_names]),
                           use.names = FALSE)
    # Fold each group's bread into its scores before computing joint HAC.
    influence <- do.call(cbind, lapply(regime_fits, function(x) {
        x$scores %*% x$bread[, macro_names, drop = FALSE]
    }))
    covariance <- hac_meat(influence)
    do.call(rbind, lapply(seq_along(macro_names), function(j) {
        R <- matrix(0, 2, length(coefficients))
        R[cbind(1:2, rep(j, 2))] <- 1
        R[cbind(1:2, j + c(3L, 6L))] <- -1
        cbind(Return = response, Sample = "Across regimes", Model = model_labels[6],
              Test = paste0(macro_names[j], ": R1 = R2 = R3"),
              wald_test(coefficients, covariance, R))
    }))
}

# One outcome per sheet, four sample panels, six model columns.
wb <- createWorkbook()
title_style <- createStyle(fontName = "Arial", fontSize = 12, textDecoration = "bold")
header_style <- createStyle(fontName = "Arial", fontSize = 11,
                            textDecoration = "bold", border = "bottom")
body_style <- createStyle(fontName = "Arial", fontSize = 11)
note_style <- createStyle(fontName = "Arial", fontSize = 10, wrapText = TRUE, valign = "top")

regression_table <- function(models) {
    terms <- c(pcs, macro_names, "(Intercept)")
    labels <- c(pcs, macro_names, "Constant")
    table <- data.frame(Variable = c(as.vector(rbind(labels, rep("", length(labels)))),
                                    "", "N", "R2", "Adjusted R2", "Delta adjusted R2", "Residual SD"))
    columns <- lapply(models, function(x) {
        present <- terms %in% names(x$coefficients)
        coefficient <- ifelse(present, sprintf("%.3f", x$coefficients[terms]), "—")
        statistic <- ifelse(present, sprintf("(%.3f)", x$statistics[terms]), "")
        c(as.vector(rbind(coefficient, statistic)), "", as.character(nobs(x$fit)),
          sprintf("%.3f", c(x$summary$r.squared, x$summary$adj.r.squared,
                            x$summary$adj.r.squared - models[[1]]$summary$adj.r.squared,
                            x$summary$sigma)))
    })
    table[model_labels] <- columns
    table
}

write_panel <- function(response, sample, models, panel) {
    row <- 2L + 25L * (panel - 1L)
    writeData(wb, response, sample, startRow = row)
    mergeCells(wb, response, cols = 1:7, rows = row)
    addStyle(wb, response, title_style, rows = row, cols = 1)
    writeData(wb, response, regression_table(models), startRow = row + 1L)
    addStyle(wb, response, header_style, rows = row + 1L, cols = 1:7, gridExpand = TRUE)
    addStyle(wb, response, body_style, rows = (row + 2L):(row + 21L),
             cols = 1:7, gridExpand = TRUE)
}

cat("\nRunning regressions and tests.\n")
test_tables <- setNames(vector("list", length(responses)), responses)
for (i in seq_along(responses)) {
    response <- responses[i]
    fits <- lapply(samples, function(rows) {
        lapply(model_macros, function(included) fit_model(response, rows, included))
    })
    within_tests <- lapply(names(fits), function(sample) {
        do.call(rbind, lapply(seq_along(model_macros), function(model) {
            model_tests(fits[[sample]][[model]], response, sample, model)
        }))
    })
    test_tables[[response]] <- rbind(do.call(rbind, within_tests), regime_tests(fits, response))
    addWorksheet(wb, response)
    invisible(Map(function(sample, panel) write_panel(response, sample, fits[[sample]], panel),
                  names(fits), seq_along(fits)))
    note <- paste(
        "rx_(t+1)^(n): one-year excess log return, in percentage points; predictors/regime at purchase month t.",
        "Parentheses: NW t-statistics; Bartlett HAC, 18 calendar-month lags, no prewhitening or finite-sample adjustment.",
        "Delta adjusted R2 is relative to model (1) within the same sample.",
        "Average returns are equal-weighted across 2-5 or 2-10 years, as indicated by sheet names.",
        "Inference is in-sample and conditional on selected regimes; p-values use normal/chi-square references.",
        sep = "\n"
    )
    writeData(wb, response, note, startRow = 102)
    mergeCells(wb, response, cols = 1:7, rows = 102:106)
    addStyle(wb, response, note_style, rows = 102, cols = 1)
    setColWidths(wb, response, cols = 1:7, widths = c(23, rep(22, 6)))
    freezePane(wb, response, firstActiveRow = 4, firstCol = TRUE)
    cat(sprintf("Completed %d/%d: %s\n", i, length(responses), response))
}
cat("\nPreparing output tables.\n")
tests <- do.call(rbind, test_tables)
rownames(tests) <- NULL
addWorksheet(wb, "Tests")
writeData(wb, "Tests", tests, headerStyle = header_style)
setColWidths(wb, "Tests", cols = 1:ncol(tests), widths = c(20, 20, 26, 31, 29, 16, 9, 16))
addStyle(wb, "Tests", createStyle(numFmt = "0.000000"),
         rows = 2:(nrow(tests) + 1L), cols = c(6, 8), gridExpand = TRUE)
freezePane(wb, "Tests", firstRow = TRUE)
addFilter(wb, "Tests", rows = 1, cols = 1:ncol(tests))

addWorksheet(wb, "PCA")
writeData(wb, "PCA", paste("Yield PCA:", format(min(dates), "%Y-%m"), "to",
                           format(max(dates), "%Y-%m"), "; centered, not standardized."))
mergeCells(wb, "PCA", cols = 1:4, rows = 1)
loadings <- data.frame(Maturity_months = c(3, 6, 9, 12, seq(24, 120, 12)),
                       yield_pca$rotation[, 1:3, drop = FALSE], row.names = NULL)
writeData(wb, "PCA", loadings, startRow = 3, headerStyle = header_style)
shares <- yield_pca$sdev[1:3]^2 / sum(yield_pca$sdev^2)
writeData(wb, "PCA", data.frame(PC = pcs, Variance_share = shares,
                               Cumulative_share = cumsum(shares)),
          startRow = 19, headerStyle = header_style)
setColWidths(wb, "PCA", cols = 1:4, widths = 24)
addStyle(wb, "PCA", createStyle(numFmt = "0.000000"),
         rows = 4:16, cols = 2:4, gridExpand = TRUE)
addStyle(wb, "PCA", createStyle(numFmt = "0.00%"),
         rows = 20:22, cols = 2:3, gridExpand = TRUE)

if (write_output) {
    saveWorkbook(wb, output_file, overwrite = TRUE)
    cat("Workbook:", output_file, "\n")
} else {
    cat("--no-save: workbook retained in memory; no Excel file written.\n")
}
cat("\nCompleted successfully.\n")
