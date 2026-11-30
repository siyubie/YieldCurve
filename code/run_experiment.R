# Run from the project root:
# Rscript code/run_experiment.R YieldsMacro_3reg_seed1_cp13_23_min60_rho095 configs/experiments_main_results.csv
#
# Background run:
# cd /home/siyu/YieldCurve/Code_202608 && screen -dmS revision_main scripts/run_3reg_seed1_cp13_23_min60_rho095.sh

args_all <- commandArgs(trailingOnly = FALSE)
script_arg <- args_all[grep("^--file=", args_all)]
if (length(script_arg) != 1L) {
    stop("run_experiment.R must be executed with Rscript")
}
script_path <- normalizePath(
    sub("^--file=", "", script_arg),
    winslash = "/",
    mustWork = TRUE
)
code_dir <- dirname(script_path)
project_root <- normalizePath(
    file.path(code_dir, ".."),
    winslash = "/",
    mustWork = TRUE
)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 2L) {
    stop("Usage: Rscript code/run_experiment.R [RUN_ID] [CONFIG_CSV]")
}
run_id <- if (length(args) >= 1L) args[[1L]] else NULL
config_path <- if (length(args) >= 2L) {
    normalizePath(args[[2L]], winslash = "/", mustWork = TRUE)
} else {
    file.path(project_root, "configs", "experiments_revised2025_nolag.csv")
}

required_packages <- c(
    "coda", "LaplacesDemon", "MCMCpack", "plyr", "purrr", "foreach",
    "doParallel", "iterators", "MASS", "matrixsampling", "matrixcalc",
    "dplyr", "jsonlite", "openxlsx"
)
missing_packages <- required_packages[
    !vapply(required_packages, requireNamespace, logical(1L), quietly = TRUE)
]
if (length(missing_packages) > 0L) {
    stop("Missing required R packages: ", paste(missing_packages, collapse = ", "))
}

suppressPackageStartupMessages({
    library(coda)
    library(LaplacesDemon)
    library(MCMCpack)
    library(plyr)
    library(purrr)
    library(foreach)
    library(doParallel)
    library(iterators)
    library(MASS)
    library(matrixsampling)
    library(matrixcalc)
    library(dplyr)
})

source(file.path(code_dir, "experiment_utils.R"))
source(file.path(code_dir, "Function.R"))
source(file.path(code_dir, "R", "collapsed_mu_sampler.R"))
source(file.path(code_dir, "R", "collapsed_lambda_sampler.R"))
source(file.path(code_dir, "R", "collapsed_macro_q_sampler.R"))
source(file.path(code_dir, "R", "chib_sampler.R"))
source(file.path(code_dir, "R", "split_q_chib_sampler.R"))
source(file.path(code_dir, "R", "tuned_split_q_sampler.R"))
source(file.path(code_dir, "R", "revision_pipeline.R"))

raw_config <- read.csv(
    config_path,
    stringsAsFactors = FALSE,
    check.names = FALSE
)
if (is.null(run_id)) {
    active <- which(as.integer(raw_config$active) == 1L)
    if (length(active) != 1L) {
        stop("Without RUN_ID the config must contain exactly one active row")
    }
    config_row <- raw_config[active, , drop = FALSE]
} else {
    hit <- which(as.character(raw_config$run_id) == run_id)
    if (length(hit) != 1L) stop("RUN_ID was not found exactly once: ", run_id)
    config_row <- raw_config[hit, , drop = FALSE]
}
experiment <- NormalizeExperimentConfig(config_row)
if (!identical(
    normalizePath(experiment$project_path, winslash = "/", mustWork = TRUE),
    project_root
)) {
    stop("project_path in the config does not match this project root")
}
if (!startsWith(
    normalizePath(
        ResolvePath(experiment$project_path, experiment$init_dir),
        winslash = "/",
        mustWork = TRUE
    ),
    paste0(normalizePath(code_dir, winslash = "/", mustWork = TRUE), "/")
)) {
    stop("init_dir must be inside code")
}

output_paths <- BuildOutputPaths(experiment)
if (!startsWith(
    paste0(normalizePath(output_paths$run_root, winslash = "/", mustWork = FALSE), "/"),
    paste0(normalizePath(
        file.path(project_root, "outputs"),
        winslash = "/",
        mustWork = TRUE
    ), "/")
)) {
    stop("Output directory must be inside outputs")
}
CreateOutputDirectories(output_paths)
if (file.exists(file.path(output_paths$run_root, "STATUS_COMPLETE"))) {
    stop("This revision run is already complete: ", output_paths$run_root)
}

log_path <- file.path(output_paths$run_root, "log.txt")
is_resume <- dir.exists(output_paths$run_root) &&
    length(list.files(output_paths$run_root, recursive = TRUE)) > 0L
log_con <- file(log_path, open = if (is_resume) "at" else "wt")
output_sink_base <- sink.number()
message_sink_base <- sink.number(type = "message")
sink(log_con)
sink(log_con, type = "message")
options(revision_log_connection = log_con)
options(split_q_log_connection = log_con)
options(tuned_chib_log_connection = log_con)
success <- FALSE
started <- Sys.time()
on.exit({
    if (!success) {
        try(writeLines(
            c(
                paste("failed_or_interrupted", revision_timestamp()),
                paste("log", log_path)
            ),
            file.path(output_paths$run_root, "STATUS_FAILED")
        ), silent = TRUE)
    }
    if (sink.number(type = "message") > message_sink_base) sink(type = "message")
    while (sink.number() > output_sink_base) sink()
    if (isOpen(log_con)) close(log_con)
}, add = TRUE)

cat("===== Revision main-results run =====\n")
cat("start_time:", revision_timestamp(started), "\n")
cat("mode:", if (is_resume) "resume" else "new", "\n")
cat("run_id:", experiment$run_id, "\n")
cat("code_dir:", code_dir, "\n")
cat("config:", config_path, "\n")
cat("output:", output_paths$run_root, "\n")
cat("log:", log_path, "\n")
cat("available_cores:", parallel::detectCores(), "\n")
cat("load_average:", paste(
    sprintf("%.2f", split_q_load_average()), collapse = "/"
), "\n")
if (identical(as.integer(experiment$target_regimes), 1L)) {
    cat("algorithm: full MCMC -> own-seed theta_star -> verified Chib, for the root model\n")
    cat("tree: disabled; all observations fixed to the root regime\n\n")
} else {
    cat("algorithm: full MCMC -> own-seed theta_star -> verified Chib, inside each candidate\n")
    cat("tree: all legal candidates at split 1, then all legal candidates at split 2\n\n")
}
flush(log_con)

SaveExperimentConfigUsed(experiment, output_paths)
write.csv(
    config_row,
    file.path(output_paths$run_root, "experiment_config_row_used.csv"),
    row.names = FALSE
)
source_paths <- c(
    file.path(code_dir, "run_experiment.R"),
    file.path(code_dir, "experiment_utils.R"),
    file.path(code_dir, "Function.R"),
    file.path(code_dir, "R", c(
        "collapsed_mu_sampler.R",
        "collapsed_lambda_sampler.R",
        "collapsed_macro_q_sampler.R",
        "chib_sampler.R",
        "split_q_chib_sampler.R",
        "tuned_split_q_sampler.R",
        "revision_pipeline.R"
    )),
    config_path
)
write.csv(
    data.frame(
        path = source_paths,
        md5 = unname(tools::md5sum(source_paths)),
        stringsAsFactors = FALSE
    ),
    file.path(output_paths$run_root, "source_checksums.csv"),
    row.names = FALSE
)

result <- run_revision_tree_experiment(
    experiment = experiment,
    config_row = config_row,
    output_paths = output_paths
)
saveRDS(
    result,
    file.path(output_paths$run_root, "experiment_result.rds"),
    compress = "gzip"
)
writeLines(capture.output(sessionInfo()), file.path(
    output_paths$run_root, "sessionInfo.txt"
))
writeLines(
    c(
        paste("completed", revision_timestamp()),
        paste("elapsed_seconds", sprintf("%.3f", result$elapsed_seconds))
    ),
    file.path(output_paths$run_root, "STATUS_COMPLETE")
)
if (file.exists(file.path(output_paths$run_root, "STATUS_FAILED"))) {
    unlink(file.path(output_paths$run_root, "STATUS_FAILED"))
}
success <- TRUE
