# Yields-only three-regime tree search and parameter estimation.
# The simulated yields and initialization package must already exist.
#
# Run from /home/siyu/YieldCurve/Code_202608:
# Run from the project root:
# MCMC_SEED=1 Rscript simulation_yields_only/code/run_simulation.R > simulation_yields_only/logs/run_simulation_mcmc1.log 2>&1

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

# project_root <- "/home/siyu/YieldCurve/Code_202608"
project_root <- getwd()
code_dir <- file.path(project_root, "code")

source(file.path(code_dir, "experiment_utils.R"))
source(file.path(code_dir, "Function.R"))
source(file.path(code_dir, "R", "collapsed_mu_sampler.R"))
source(file.path(code_dir, "R", "collapsed_lambda_sampler.R"))
source(file.path(code_dir, "R", "chib_sampler.R"))
source(file.path(code_dir, "R", "split_q_chib_sampler.R"))
source(file.path(code_dir, "R", "tuned_split_q_sampler.R"))
source(file.path(code_dir, "R", "revision_pipeline.R"))
source(file.path(project_root, "simulation_yields_only", "code", "R", "yields_only_pipeline.R"))

dgp_seed <- suppressWarnings(as.integer(Sys.getenv("DGP_SEED", "1001")))
mcmc_seed <- suppressWarnings(as.integer(Sys.getenv("MCMC_SEED")))
if (is.na(mcmc_seed)) stop("MCMC_SEED must be set")

config <- read.csv(
    file.path(project_root, "simulation_yields_only", "configs", "simulation_3reg.csv"),
    stringsAsFactors = FALSE,
    check.names = FALSE
)
config <- config[
    config$dgp_seed == dgp_seed & config$mcmc_seed == mcmc_seed,
    ,
    drop = FALSE
]
if (nrow(config) != 1L) stop("Exactly one configuration row must match DGP_SEED and MCMC_SEED")

inputs <- load_yields_only_inputs(config)
setup <- setup_yields_only_sampler(inputs)
result <- run_yields_only_tree_search(inputs, setup$sampler_context)
