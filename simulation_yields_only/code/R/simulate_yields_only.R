# Yields-only three-regime simulation DGP.
# This file reads the configured DGP parameters and macro split variables,
# constructs the true regimes, and generates the simulated yield panel.
#
# Run independently from /home/siyu/YieldCurve/Code_202608:
# For replication, run the following commands from the downloaded project's root directory:
# mkdir -p simulation_yields_only/logs
# Rscript simulation_yields_only/code/R/simulate_yields_only.R > simulation_yields_only/logs/simulate_yields_3reg.log 2>&1

read_dgp_parameters <- function(path) {
    x <- read.csv(path, stringsAsFactors = FALSE)
    x$regime[is.na(x$regime)] <- 0L

    get_matrix <- function(parameter, nr, nc, regime = 0L) {
        z <- x[x$parameter == parameter & x$regime == regime, ]
        z <- z[order(z$row, z$col), ]
        matrix(z$value, nrow = nr, ncol = nc, byrow = TRUE)
    }

    dgp <- list(
        lambda = get_matrix("lambda", 1, 1)[1, 1],
        A = lapply(1:3, function(r) get_matrix("A", 3, 3, r)),
        H = lapply(1:3, function(r) get_matrix("H", 3, 3, r)),
        mu = lapply(1:3, function(r) as.numeric(get_matrix("mu", 3, 1, r))),
        Q = get_matrix("Q", 13, 13),
        F0 = as.numeric(get_matrix("F0", 3, 1)),
        P0 = get_matrix("P0", 3, 3),
        init_A = get_matrix("init_A", 3, 3)
    )
    dgp
}

build_true_regime <- function(config) {
    start_ym <- as.integer(config$ym_start)
    end_ym <- as.integer(config$ym_end)
    start_date <- as.Date(sprintf("%04d-%02d-01", start_ym %/% 100, start_ym %% 100))
    end_date <- as.Date(sprintf("%04d-%02d-01", end_ym %/% 100, end_ym %% 100))
    dates <- as.integer(format(seq(start_date, end_date, by = "month"), "%Y%m"))

    split_path <- file.path(config$project_path, config$split_file)
    split_data <- read.csv(split_path, stringsAsFactors = FALSE, check.names = FALSE)

    first_left <- split_data[[config$true_split1_var]] <= as.numeric(config$true_split1_cut)
    second_left <- split_data[[config$true_split2_var]] <= as.numeric(config$true_split2_cut)
    regime <- ifelse(!first_left, 1L, ifelse(second_left, 2L, 3L))
    counts <- tabulate(regime, nbins = 3)
    message("True regime counts: ", paste(counts, collapse = ", "))

    list(dates = dates, regime = regime, counts = counts)
}

nelson_siegel_loadings <- function(lambda, tau) {
    lambda_tau <- lambda * tau
    slope <- (1 - exp(-lambda_tau)) / lambda_tau
    cbind(level = 1, slope = slope, curvature = slope - exp(-lambda_tau))
}

rmvnorm_one <- function(mean, covariance) {
    as.numeric(mean + t(chol(covariance)) %*% rnorm(length(mean)))
}

simulate_yields_only <- function(config) {
    dgp_path <- file.path(config$project_path, config$dgp_parameter_file)
    dgp <- read_dgp_parameters(dgp_path)
    regime_data <- build_true_regime(config)
    tau <- as.numeric(strsplit(as.character(config$tau_months), ";", fixed = TRUE)[[1]])
    Lambda <- nelson_siegel_loadings(dgp$lambda, tau)
    T <- length(regime_data$regime)

    set.seed(as.integer(config$dgp_seed))
    F_pre <- rmvnorm_one(dgp$F0, dgp$P0)
    factors <- matrix(0, T, 3)
    yields <- matrix(0, T, length(tau))

    r <- regime_data$regime[1]
    factors[1, ] <- as.numeric(
        dgp$init_A %*% F_pre + rmvnorm_one(rep(0, 3), dgp$H[[r]])
    )
    yields[1, ] <- as.numeric(
        Lambda %*% (factors[1, ] + dgp$mu[[r]]) +
            rmvnorm_one(rep(0, length(tau)), dgp$Q)
    )

    for (t in 2:T) {
        r <- regime_data$regime[t]
        eta_t <- rmvnorm_one(rep(0, 3), dgp$H[[r]])
        epsilon_t <- rmvnorm_one(rep(0, length(tau)), dgp$Q)

        factors[t, ] <- as.numeric(
            dgp$A[[regime_data$regime[t - 1]]] %*% factors[t - 1, ] + eta_t
        )
        yields[t, ] <- as.numeric(
            Lambda %*% (factors[t, ] + dgp$mu[[r]]) + epsilon_t
        )
    }

    list(
        dates = regime_data$dates,
        true_regime = regime_data$regime,
        regime_counts = regime_data$counts,
        F_pre = F_pre,
        latent_factors = factors,
        simulated_yields = yields,
        Lambda = Lambda,
        tau = tau
    )
}

configs <- read.csv(
    "simulation_yields_only/configs/simulation_3reg.csv",
    stringsAsFactors = FALSE,
    check.names = FALSE
)
dgp_seed <- as.integer(Sys.getenv("DGP_SEED", "1001"))
config <- configs[configs$dgp_seed == dgp_seed, ][1, ]
start_time <- Sys.time()
message("Simulation started: ", start_time)

simulation <- simulate_yields_only(config)
output_file <- file.path(config$project_path, config$simulated_yields_file)
dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
colnames(simulation$simulated_yields) <- paste(simulation$tau, "m")
write.csv(cbind(date = simulation$dates, simulation$simulated_yields),
          output_file, row.names = FALSE)

end_time <- Sys.time()
message("Simulated yields saved: ", output_file)
message("Simulation ended: ", end_time)
message("Elapsed seconds: ", round(as.numeric(end_time - start_time, units = "secs"), 2))
