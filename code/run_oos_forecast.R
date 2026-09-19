# Run from the project root after all annual estimates are complete:
# Rscript code/run_oos_forecast.R

args_all <- commandArgs(trailingOnly = FALSE)
script_arg <- args_all[grep("^--file=", args_all)]
if (length(script_arg) != 1L) stop("run_oos_forecast.R must be executed with Rscript")
code_dir <- dirname(normalizePath(
    sub("^--file=", "", script_arg), winslash = "/", mustWork = TRUE
))
project_root <- normalizePath(file.path(code_dir, ".."), winslash = "/", mustWork = TRUE)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Usage: Rscript code/run_oos_forecast.R [CONFIG_CSV]")
config_path <- if (length(args) == 1L) {
    normalizePath(args[[1L]], winslash = "/", mustWork = TRUE)
} else {
    file.path(project_root, "configs", "experiments_oos_3reg.csv")
}

source(file.path(code_dir, "experiment_utils.R"))
source(file.path(code_dir, "Function.R"))
source(file.path(code_dir, "R", "oos_forecast.R"))

# Load the annual configurations and the two common OOS input files once.
config <- read.csv(config_path, stringsAsFactors = FALSE, check.names = FALSE)
config <- config[order(as.integer(config$ym_end)), , drop = FALSE]
data_dir <- file.path(project_root, "Data")
monthly_information <- read.csv(file.path(
    data_dir, "OOS", "Annual", "RealTimeOOS_MonthlyInformation_201501_202512.csv"
), stringsAsFactors = FALSE)
monthly_information$date <- sprintf("%06d", as.integer(monthly_information$date))

realized_yields <- read.csv(
    file.path(data_dir, "yields_197108_202512.csv"), stringsAsFactors = FALSE
)
names(realized_yields) <- gsub("^X([0-9]+)\\.m$", "\\1m", names(realized_yields))
realized_yields$date <- sprintf("%06d", as.integer(realized_yields$date))
row.names(realized_yields) <- realized_yields$date
realized_yields$date <- NULL

# Each annual fit forecasts the following twelve months with its fixed tree and parameters.
annual_forecasts <- vector("list", nrow(config))
for (i in seq_len(nrow(config))) {
    cat(sprintf("Forecasting %s from cutoff %s\n", config$year_end[[i]] + 1L, config$ym_end[[i]]))
    annual_fit <- load_annual_fit(config[i, , drop = FALSE])
    annual_forecasts[[i]] <- forecast_one_year(
        annual_fit, monthly_information, realized_yields
    )
}

results <- summarize_oos(annual_forecasts, realized_yields)
output_dir <- file.path(project_root, "outputs", "OOS_3reg", "Forecasts")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(results$monthly, file.path(
    output_dir, "OOS_3reg_MonthlyForecasts_201501_202512.csv"
), row.names = FALSE)
write.csv(results$rmse, file.path(
    output_dir, "OOS_3reg_RMSE_201501_202512.csv"
), row.names = FALSE)
cat("OOS forecasts saved in:", output_dir, "\n")
