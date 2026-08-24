chib_timestamp <- function(time = Sys.time()) {
    format(time, "%Y-%m-%d %H:%M:%S %Z")
}

chib_elapsed <- function(seconds) {
    seconds <- max(0, as.numeric(seconds))
    sprintf(
        "%02d:%02d:%02d",
        floor(seconds / 3600),
        floor((seconds %% 3600) / 60),
        floor(seconds %% 60)
    )
}

chib_log <- function(stage, ...) {
    line <- paste0(
        "[", chib_timestamp(), "] [", stage, "] ",
        paste0(..., collapse = "")
    )
    cat(line, "\n", sep = "")
    connection <- getOption("tuned_chib_log_connection")
    if (!is.null(connection)) try(flush(connection), silent = TRUE)
    invisible(line)
}

chib_atomic_save_rds <- function(object, path, compress = "gzip") {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    temporary_path <- paste0(path, ".next.", Sys.getpid())
    saveRDS(object, temporary_path, compress = compress)
    if (!file.rename(temporary_path, path)) {
        unlink(temporary_path)
        stop("Unable to atomically replace: ", path)
    }
    invisible(path)
}

load_single_regime_marglik_context <- function(config_path, project_root,
                                                output_dir, seed) {
    raw_config <- read.csv(
        config_path,
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
    if (nrow(raw_config) != 1L) {
        stop("The experiment config must contain exactly one row")
    }
    if (!("test_fixed_regimes" %in% names(raw_config)) ||
        as.integer(raw_config$test_fixed_regimes[[1L]]) != 1L) {
        stop("The experiment must explicitly set test_fixed_regimes=1")
    }

    experiment <- NormalizeExperimentConfig(raw_config)
    experiment$target_regimes <- 1L
    experiment$seed <- as.integer(seed)
    model_spec <- BuildModelSpec(experiment)
    init_values <- LoadInitialValues(experiment, model_spec)
    prior_spec <- BuildPriorSpec(experiment, model_spec, init_values)
    output_paths <- list(
        run_root = output_dir,
        inputpath = file.path(project_root, "Data"),
        outputpath = output_dir,
        RData_path = output_dir,
        RegimeOutput_path = output_dir
    )
    AssignExperimentGlobals(
        experiment,
        model_spec,
        prior_spec,
        init_values,
        output_paths
    )

    data_obj <- LoadExperimentData(
        experiment,
        model_spec,
        output_paths$inputpath
    )
    y <- as.matrix(
        data_obj$yields_char[, model_spec$name_yields, drop = FALSE]
    )
    storage.mode(y) <- "double"
    regime <- rep(1L, nrow(y))
    sampler_context <- BuildSamplerContext(
        F0 = init_values$F0,
        P0 = init_values$P0,
        init_A = init_values$init_A
    )

    list(
        experiment = experiment,
        model_spec = model_spec,
        init_values = init_values,
        data_obj = data_obj,
        y = y,
        regime = regime,
        T = nrow(y),
        sampler_context = sampler_context
    )
}

parse_chib_settings <- function(config_path) {
    config <- read.csv(config_path, stringsAsFactors = FALSE, check.names = FALSE)
    required <- c(
        "chib_workers",
        "chib_grid_sizes",
        "chib_progress_chunk_size",
        "chib_chain_checkpoint_every",
        "chib_chain_progress_every",
        "chib_diagnostic_chunk_size"
    )
    missing <- setdiff(required, names(config))
    if (length(missing) > 0L) {
        stop("Missing Chib config field(s): ", paste(missing, collapse = ", "))
    }
    grid_sizes <- as.integer(strsplit(
        as.character(config$chib_grid_sizes[[1L]]),
        ";",
        fixed = TRUE
    )[[1L]])
    integer_settings <- c(
        workers = as.integer(config$chib_workers[[1L]]),
        progress_chunk_size = as.integer(config$chib_progress_chunk_size[[1L]]),
        chain_checkpoint_every = as.integer(config$chib_chain_checkpoint_every[[1L]]),
        chain_progress_every = as.integer(config$chib_chain_progress_every[[1L]]),
        diagnostic_chunk_size = as.integer(config$chib_diagnostic_chunk_size[[1L]])
    )
    if (any(!is.finite(integer_settings)) || any(integer_settings < 1L)) {
        stop("All integer Chib settings must be positive")
    }
    if (length(grid_sizes) < 2L || any(!is.finite(grid_sizes)) ||
        any(grid_sizes < 3L) || any(grid_sizes %% 2L == 0L) ||
        is.unsorted(grid_sizes, strictly = TRUE)) {
        stop("chib_grid_sizes must be increasing odd integers")
    }
    finest_intervals <- max(grid_sizes) - 1L
    if (any(finest_intervals %% (grid_sizes - 1L) != 0L)) {
        stop("All lambda grids must be nested within the finest grid")
    }

    as.list(c(integer_settings, list(grid_sizes = grid_sizes)))
}

select_common_theta_parallel <- function(sampler_results, seeds, regime, T, y,
                                         sampler_context, workers,
                                         progress_chunk_size,
                                         checkpoint_path) {
    draw_lists <- lapply(sampler_results, get_retained_draws)
    draw_counts <- vapply(draw_lists, length, integer(1L))
    pooled_draws <- unlist(draw_lists, recursive = FALSE)
    n_draws <- length(pooled_draws)
    workers <- max(1L, min(as.integer(workers), parallel::detectCores(), n_draws))

    if (file.exists(checkpoint_path)) {
        checkpoint <- readRDS(checkpoint_path)
        if (!identical(checkpoint$draw_counts, draw_counts) ||
            !identical(checkpoint$seeds, as.integer(seeds))) {
            stop("Common-theta checkpoint does not match current full chains")
        }
        log_lik <- checkpoint$log_lik
        log_prior <- checkpoint$log_prior
        chib_log(
            "theta", "resuming with ", sum(is.finite(log_lik)), "/", n_draws,
            " draws evaluated"
        )
    } else {
        log_lik <- rep(NA_real_, n_draws)
        log_prior <- rep(NA_real_, n_draws)
    }

    pending <- which(!is.finite(log_lik) | !is.finite(log_prior))
    started <- Sys.time()
    completed_at_start <- n_draws - length(pending)
    if (length(pending) > 0L) {
        batches <- split(
            pending,
            ceiling(seq_along(pending) / as.integer(progress_chunk_size))
        )
        for (batch in batches) {
            evaluator <- function(index) {
                theta <- theta_from_draw(pooled_draws[[index]])
                likelihood <- KalmanLogLik(
                    sampler_context$F0,
                    sampler_context$P0,
                    sampler_context$init_A,
                    theta$Hlist,
                    theta$Q,
                    theta$Alist,
                    theta$mulist,
                    regime,
                    def_lambda(theta$lambda),
                    T,
                    y
                )
                c(
                    log_lik = likelihood,
                    log_prior = log_prior_theta(theta, sampler_context)
                )
            }
            values <- if (workers == 1L) {
                lapply(batch, evaluator)
            } else {
                parallel::mclapply(
                    batch,
                    evaluator,
                    mc.cores = min(workers, length(batch)),
                    mc.preschedule = TRUE,
                    mc.set.seed = FALSE
                )
            }
            values <- do.call(rbind, values)
            if (!is.matrix(values) || nrow(values) != length(batch) ||
                any(!is.finite(values))) {
                stop("Common-theta parallel evaluation returned invalid values")
            }
            log_lik[batch] <- values[, "log_lik"]
            log_prior[batch] <- values[, "log_prior"]
            chib_atomic_save_rds(
                list(
                    version = 1L,
                    seeds = as.integer(seeds),
                    draw_counts = draw_counts,
                    log_lik = log_lik,
                    log_prior = log_prior
                ),
                checkpoint_path,
                compress = FALSE
            )

            elapsed <- as.numeric(difftime(Sys.time(), started, units = "secs"))
            completed <- sum(is.finite(log_lik) & is.finite(log_prior))
            rate <- (completed - completed_at_start) /
                max(elapsed, .Machine$double.eps)
            eta <- (n_draws - completed) / max(rate, .Machine$double.eps)
            chib_log(
                "theta", "draws ", completed, "/", n_draws,
                " (", sprintf("%.1f", 100 * completed / n_draws), "%)",
                "; elapsed=", chib_elapsed(elapsed),
                "; rate=", sprintf("%.2f", rate), " draws/s",
                "; ETA=", chib_elapsed(eta)
            )
        }
    }

    log_kernel <- log_lik + log_prior
    if (all(!is.finite(log_kernel))) stop("No finite pooled posterior kernel")
    pooled_index <- which.max(log_kernel)
    source_chain <- which(pooled_index <= cumsum(draw_counts))[[1L]]
    previous_count <- if (source_chain == 1L) {
        0L
    } else {
        sum(draw_counts[seq_len(source_chain - 1L)])
    }
    source_draw <- pooled_index - previous_count

    list(
        theta_star_selection = "pooled_tuned_retained_draw_approx_posterior_mode",
        theta_star = theta_from_draw(pooled_draws[[pooled_index]]),
        draw_star = pooled_draws[[pooled_index]],
        log_lik_star = log_lik[[pooled_index]],
        log_prior_star = log_prior[[pooled_index]],
        log_kernel_star = log_kernel[[pooled_index]],
        log_kernel_draws = log_kernel,
        n_post = n_draws,
        source_seed = as.integer(seeds[[source_chain]]),
        source_draw = as.integer(source_draw),
        pooled_index = as.integer(pooled_index),
        pooled_seeds = as.integer(seeds),
        draws_per_seed = draw_counts
    )
}

allowed_tuned_chib_blocks <- c("Q", "H", "mu", "lambda", "A")

validate_tuned_fixed_blocks <- function(fixed_blocks, theta_fixed) {
    unknown <- setdiff(fixed_blocks, allowed_tuned_chib_blocks)
    if (length(unknown) > 0L) {
        stop("Unknown fixed block(s): ", paste(unknown, collapse = ", "))
    }
    if (length(fixed_blocks) > 0L && is.null(theta_fixed)) {
        stop("theta_fixed is required when fixed_blocks is non-empty")
    }
}

one_gibbs_step_tuned_chib <- function(state, sampler_context, regime, T, y,
                                      lambda_proposal_variance,
                                      fixed_blocks = character(),
                                      theta_fixed = NULL) {
    validate_tuned_fixed_blocks(fixed_blocks, theta_fixed)
    state <- copy_theta_to_state(state, theta_fixed, fixed_blocks)
    stage_seconds <- c(
        collapsed_mu = 0,
        collapsed_lambda = 0,
        ffbs = 0,
        parameter_blocks = 0
    )

    if (!("mu" %in% fixed_blocks)) {
        started <- proc.time()[[3L]]
        mu_params <- build_collapsed_mu_params_kalman(
            Hlist = state$Hlist,
            Q = state$Q,
            Alist = state$Alist,
            lambda_value = state$lambda,
            regime = regime,
            y = y,
            sampler_context = sampler_context
        )
        mu_draw <- draw_collapsed_mu_from_params(mu_params)
        state$mulist <- mu_draw$mulist
        current_lambda_log_target <- collapsed_mu_loglik_at_draw(
            mu_draw$mu_vector,
            mu_params
        )
        stage_seconds[["collapsed_mu"]] <- proc.time()[[3L]] - started
    } else {
        current_lambda_log_target <- NULL
    }

    if (!("lambda" %in% fixed_blocks)) {
        started <- proc.time()[[3L]]
        if (is.null(current_lambda_log_target)) {
            current_lambda_log_target <- log_collapsed_lambda_target(
                state$lambda,
                state$Hlist,
                state$Q,
                state$Alist,
                state$mulist,
                regime,
                T,
                y,
                sampler_context
            )
        }
        lambda_draw <- sample_lambda_collapsed_kalman(
            lambda_current = state$lambda,
            current_log_target = current_lambda_log_target,
            Hlist = state$Hlist,
            Q = state$Q,
            Alist = state$Alist,
            mulist = state$mulist,
            regime = regime,
            T = T,
            y = y,
            proposal_variance = lambda_proposal_variance,
            sampler_context = sampler_context
        )
        state$lambda <- lambda_draw$lambda
        lambda_accepted <- lambda_draw$accepted
        lambda_log_accept_ratio <- lambda_draw$log_accept_ratio
        stage_seconds[["collapsed_lambda"]] <- proc.time()[[3L]] - started
    } else {
        lambda_accepted <- NA
        lambda_log_accept_ratio <- NA_real_
    }

    started <- proc.time()[[3L]]
    listpost <- FFBS(
        sampler_context$F0,
        sampler_context$P0,
        sampler_context$init_A,
        state$Hlist,
        state$Q,
        state$Alist,
        state$mulist,
        regime,
        def_lambda(state$lambda),
        T,
        y
    )
    state$F_path <- listpost$F
    state$F_pre <- listpost$F_pre
    stage_seconds[["ffbs"]] <- proc.time()[[3L]] - started

    started <- proc.time()[[3L]]
    if (!("Q" %in% fixed_blocks)) {
        state$Q <- sample_Q_given_F_mu_lambda(
            state$F_path,
            state$mulist,
            state$lambda,
            regime,
            y,
            sampler_context
        )
    }
    if (!("H" %in% fixed_blocks)) {
        state$Hlist <- sample_H_given_F_A(
            state$F_path,
            state$F_pre,
            state$Alist,
            regime,
            sampler_context
        )
    }
    if (!("A" %in% fixed_blocks)) {
        state$Alist <- sample_A_given_F_H(
            state$F_path,
            state$Hlist,
            regime,
            sampler_context
        )
    }
    stage_seconds[["parameter_blocks"]] <- proc.time()[[3L]] - started
    state <- copy_theta_to_state(state, theta_fixed, fixed_blocks)

    list(
        state = state,
        forward_filter_loglik = as.numeric(listpost$forward_filter_loglik),
        lambda_accepted = lambda_accepted,
        lambda_log_accept_ratio = lambda_log_accept_ratio,
        stage_seconds = stage_seconds
    )
}

minimal_ordinate_draw <- function(block, state) {
    switch(
        block,
        H = list(
            F_path = state$F_path,
            F_pre = state$F_pre,
            Alist = state$Alist
        ),
        mu = list(
            Q = state$Q,
            Hlist = state$Hlist,
            Alist = state$Alist,
            lambda = state$lambda
        ),
        lambda = list(
            Q = state$Q,
            Hlist = state$Hlist,
            Alist = state$Alist,
            mulist = state$mulist
        ),
        A = list(F_path = state$F_path, Hlist = state$Hlist),
        stop("Unsupported reduced-chain block: ", block)
    )
}

run_tuned_chib_reduced_chain <- function(block, theta_star, initial_draw,
                                         fixed_blocks, M, burnin, mcmc_step,
                                         regime, T, y,
                                         lambda_proposal_variance, rng_seed,
                                         sampler_context, result_path,
                                         checkpoint_every, progress_every) {
    M <- as.integer(M)
    burnin <- as.integer(burnin)
    mcmc_step <- as.integer(mcmc_step)
    n_total <- burnin + M * mcmc_step
    retained_iterations <- make_retained_indices(M, burnin, mcmc_step)
    expected_config <- list(
        version = 2L,
        algorithm = "latent_presample_state_v1",
        block = block,
        fixed_blocks = fixed_blocks,
        M = M,
        burnin = burnin,
        mcmc_step = mcmc_step,
        n_total = n_total,
        lambda_proposal_variance = as.numeric(lambda_proposal_variance),
        rng_seed = as.integer(rng_seed)
    )

    if (file.exists(result_path)) {
        saved <- readRDS(result_path)
        if (!identical(saved$config, expected_config)) {
            stop("Reduced-chain file does not match requested block: ", block)
        }
        if (isTRUE(saved$complete)) {
            chib_log(block, "loading completed reduced chain: ", result_path)
            return(saved)
        }
        state <- saved$state
        draws <- saved$draws
        retained_pos <- saved$retained_pos
        start_iter <- saved$iter + 1L
        elapsed_before <- saved$elapsed_seconds
        stage_totals <- saved$stage_totals
        accepted <- saved$accepted
        proposed <- saved$proposed
        assign(".Random.seed", saved$rng_state, envir = .GlobalEnv)
        chib_log(block, "resuming after iteration ", saved$iter, "/", n_total)
    } else {
        set.seed(as.integer(rng_seed))
        state <- list(
            Q = initial_draw$Q,
            Hlist = initial_draw$Hlist,
            Alist = initial_draw$Alist,
            mulist = initial_draw$mulist,
            lambda = initial_draw$lambda,
            F_path = initial_draw$F_path,
            F_pre = initial_draw$F_pre
        )
        state <- copy_theta_to_state(state, theta_star, fixed_blocks)
        draws <- vector("list", M)
        retained_pos <- 1L
        start_iter <- 1L
        elapsed_before <- 0
        stage_totals <- c(
            collapsed_mu = 0,
            collapsed_lambda = 0,
            ffbs = 0,
            parameter_blocks = 0
        )
        accepted <- 0L
        proposed <- 0L
    }

    segment_started <- proc.time()[[3L]]
    segment_start_iter <- start_iter - 1L
    chib_log(
        block, "reduced chain start: total=", n_total,
        ", burnin=", burnin, ", retained=", M,
        ", fixed=", paste(fixed_blocks, collapse = ","),
        ", seed=", rng_seed
    )

    if (start_iter <= n_total) {
        for (iter in seq.int(start_iter, n_total)) {
            step <- one_gibbs_step_tuned_chib(
                state,
                sampler_context,
                regime,
                T,
                y,
                lambda_proposal_variance,
                fixed_blocks,
                theta_star
            )
            state <- step$state
            stage_totals <- stage_totals + step$stage_seconds
            if (!is.na(step$lambda_accepted)) {
                proposed <- proposed + 1L
                accepted <- accepted + as.integer(step$lambda_accepted)
            }

            if (retained_pos <= M &&
                iter == retained_iterations[[retained_pos]]) {
                draws[[retained_pos]] <- minimal_ordinate_draw(block, state)
                retained_pos <- retained_pos + 1L
            }

            elapsed <- elapsed_before + proc.time()[[3L]] - segment_started
            if (iter %% as.integer(progress_every) == 0L || iter == n_total) {
                completed_segment <- iter - segment_start_iter
                segment_elapsed <- proc.time()[[3L]] - segment_started
                rate <- completed_segment / max(segment_elapsed, .Machine$double.eps)
                eta <- (n_total - iter) / max(rate, .Machine$double.eps)
                acceptance <- if (proposed == 0L) NA_real_ else accepted / proposed
                chib_log(
                    block, "iteration ", iter, "/", n_total,
                    " (", sprintf("%.1f", 100 * iter / n_total), "%)",
                    "; elapsed=", chib_elapsed(elapsed),
                    "; rate=", sprintf("%.3f", rate), " iter/s",
                    "; ETA=", chib_elapsed(eta),
                    "; lambda_acceptance=", sprintf("%.4f", acceptance)
                )
            }

            if (iter %% as.integer(checkpoint_every) == 0L || iter == n_total) {
                chib_atomic_save_rds(
                    list(
                        complete = FALSE,
                        config = expected_config,
                        iter = as.integer(iter),
                        state = state,
                        draws = draws,
                        retained_pos = as.integer(retained_pos),
                        elapsed_seconds = as.numeric(elapsed),
                        stage_totals = stage_totals,
                        accepted = accepted,
                        proposed = proposed,
                        rng_state = get(".Random.seed", envir = .GlobalEnv)
                    ),
                    result_path,
                    compress = FALSE
                )
            }
        }
    }

    if (retained_pos != M + 1L || any(vapply(draws, is.null, logical(1L)))) {
        stop("Reduced chain did not retain all draws for block ", block)
    }
    elapsed_total <- elapsed_before + proc.time()[[3L]] - segment_started
    result <- list(
        complete = TRUE,
        config = expected_config,
        draws = draws,
        diagnostics = list(
            lambda_acceptance = if (proposed == 0L) NA_real_ else accepted / proposed,
            retained_draws = M
        ),
        timing = list(
            elapsed_seconds = as.numeric(elapsed_total),
            stage_seconds = stage_totals
        )
    )
    chib_atomic_save_rds(result, result_path, compress = "gzip")
    chib_log(
        block, "reduced chain complete; elapsed=", chib_elapsed(elapsed_total)
    )
    result
}

stack_theta_mu <- function(theta_star) {
    as.numeric(unlist(theta_star$mulist, recursive = TRUE, use.names = FALSE))
}

log_collapsed_mu_ordinate_draw <- function(theta_star, draw, regime, y,
                                           sampler_context) {
    params <- build_collapsed_mu_params_kalman(
        Hlist = draw$Hlist,
        Q = draw$Q,
        Alist = draw$Alist,
        lambda_value = draw$lambda,
        regime = regime,
        y = y,
        sampler_context = sampler_context
    )
    mu_star <- stack_theta_mu(theta_star)
    difference <- mu_star - params$mean
    transformed <- as.numeric(params$chol_precision %*% difference)
    as.numeric(
        -0.5 * length(mu_star) * log(2 * pi) +
            sum(log(diag(params$chol_precision))) -
            0.5 * sum(transformed^2)
    )
}

log_trapezoid_integral <- function(log_values, lower, upper) {
    if (length(log_values) < 3L || any(!is.finite(log_values))) {
        stop("Lambda-grid log targets must be finite")
    }
    maximum <- max(log_values)
    weights <- rep(1, length(log_values))
    weights[c(1L, length(weights))] <- 0.5
    delta <- (upper - lower) / (length(log_values) - 1L)
    maximum + log(sum(weights * exp(log_values - maximum))) + log(delta)
}

log_collapsed_lambda_ordinate_grids <- function(theta_star, draw, regime, T,
                                                y, sampler_context,
                                                grid_sizes) {
    lower <- sampler_context$lower_unif
    upper <- sampler_context$upper_unif
    finest_size <- max(grid_sizes)
    fine_grid <- seq(lower, upper, length.out = finest_size)
    fine_targets <- vapply(
        fine_grid,
        log_collapsed_lambda_target,
        numeric(1L),
        Hlist = draw$Hlist,
        Q = draw$Q,
        Alist = draw$Alist,
        mulist = draw$mulist,
        regime = regime,
        T = T,
        y = y,
        sampler_context = sampler_context
    )
    target_star <- log_collapsed_lambda_target(
        theta_star$lambda,
        draw$Hlist,
        draw$Q,
        draw$Alist,
        draw$mulist,
        regime,
        T,
        y,
        sampler_context
    )
    vapply(grid_sizes, function(grid_size) {
        stride <- (finest_size - 1L) %/% (grid_size - 1L)
        indices <- seq.int(1L, finest_size, by = stride)
        target_star - log_trapezoid_integral(
            fine_targets[indices],
            lower,
            upper
        )
    }, numeric(1L))
}

summarize_log_weights <- function(values, diagnostic_chunk_size = 500L) {
    if (length(values) == 0L || any(!is.finite(values))) {
        stop("All ordinate log-density values must be finite")
    }
    maximum <- max(values)
    relative <- exp(values - maximum)
    weight_sum <- sum(relative)
    chunk_id <- ceiling(seq_along(values) / as.integer(diagnostic_chunk_size))
    chunks <- split(values, chunk_id)
    chunk_log_means <- vapply(chunks, log_mean_exp, numeric(1L))
    quantiles <- stats::quantile(
        values,
        c(0, 0.25, 0.5, 0.75, 0.9, 0.99, 1),
        names = FALSE
    )

    list(
        log_mean = as.numeric(maximum + log(weight_sum) - log(length(values))),
        weight_ess = as.numeric(weight_sum^2 / sum(relative^2)),
        maximum_weight_share = as.numeric(max(relative) / weight_sum),
        maximum_index = as.integer(which.max(values)),
        chunk_log_mean_mcse = if (length(chunk_log_means) > 1L) {
            stats::sd(chunk_log_means) / sqrt(length(chunk_log_means))
        } else {
            NA_real_
        },
        minimum = quantiles[[1L]],
        q25 = quantiles[[2L]],
        median = quantiles[[3L]],
        q75 = quantiles[[4L]],
        q90 = quantiles[[5L]],
        q99 = quantiles[[6L]],
        maximum = quantiles[[7L]],
        chunk_log_means = chunk_log_means
    )
}

evaluate_log_ordinate_parallel <- function(stage, draws, evaluator, workers,
                                           progress_chunk_size,
                                           diagnostic_chunk_size,
                                           result_path) {
    n_draws <- length(draws)
    workers <- max(1L, min(as.integer(workers), parallel::detectCores(), n_draws))
    if (file.exists(result_path)) {
        result <- readRDS(result_path)
        if (length(result$values) != n_draws) {
            stop(stage, " ordinate checkpoint does not match current draws")
        }
        if (isTRUE(result$complete)) return(result)
        values <- result$values
        elapsed_before <- result$elapsed_seconds
    } else {
        values <- rep(NA_real_, n_draws)
        elapsed_before <- 0
    }

    pending <- which(!is.finite(values))
    started <- Sys.time()
    completed_at_start <- n_draws - length(pending)
    chib_log(
        stage, "ordinate evaluation start: draws=", n_draws,
        ", workers=", workers, ", completed=", completed_at_start
    )
    if (length(pending) > 0L) {
        batches <- split(
            pending,
            ceiling(seq_along(pending) / as.integer(progress_chunk_size))
        )
        for (batch in batches) {
            batch_values <- if (workers == 1L) {
                vapply(batch, evaluator, numeric(1L))
            } else {
                unlist(
                    parallel::mclapply(
                        batch,
                        evaluator,
                        mc.cores = min(workers, length(batch)),
                        mc.preschedule = TRUE,
                        mc.set.seed = FALSE
                    ),
                    use.names = FALSE
                )
            }
            if (length(batch_values) != length(batch) ||
                any(!is.finite(batch_values))) {
                stop(stage, " parallel ordinate evaluation returned invalid values")
            }
            values[batch] <- batch_values
            elapsed <- elapsed_before + as.numeric(difftime(
                Sys.time(),
                started,
                units = "secs"
            ))
            chib_atomic_save_rds(
                list(
                    complete = FALSE,
                    values = values,
                    workers = workers,
                    elapsed_seconds = elapsed
                ),
                result_path,
                compress = FALSE
            )
            completed <- sum(is.finite(values))
            session_elapsed <- as.numeric(difftime(Sys.time(), started, units = "secs"))
            rate <- (completed - completed_at_start) /
                max(session_elapsed, .Machine$double.eps)
            eta <- (n_draws - completed) / max(rate, .Machine$double.eps)
            chib_log(
                stage, "draws ", completed, "/", n_draws,
                " (", sprintf("%.1f", 100 * completed / n_draws), "%)",
                "; elapsed=", chib_elapsed(elapsed),
                "; rate=", sprintf("%.3f", rate), " draws/s",
                "; ETA=", chib_elapsed(eta)
            )
        }
    }
    result <- list(
        complete = TRUE,
        values = values,
        summary = summarize_log_weights(values, diagnostic_chunk_size),
        workers = workers,
        elapsed_seconds = elapsed_before + as.numeric(difftime(
            Sys.time(),
            started,
            units = "secs"
        ))
    )
    chib_atomic_save_rds(result, result_path, compress = "gzip")
    result
}

evaluate_lambda_ordinate_parallel <- function(theta_star, draws, regime, T, y,
                                              sampler_context, grid_sizes,
                                              workers, progress_chunk_size,
                                              diagnostic_chunk_size,
                                              result_path) {
    n_draws <- length(draws)
    workers <- max(1L, min(as.integer(workers), parallel::detectCores(), n_draws))
    column_names <- paste0("grid_", grid_sizes)

    if (file.exists(result_path)) {
        result <- readRDS(result_path)
        if (!identical(result$grid_sizes, as.integer(grid_sizes)) ||
            nrow(result$values) != n_draws) {
            stop("Lambda-ordinate checkpoint does not match current settings")
        }
        if (isTRUE(result$complete)) return(result)
        values <- result$values
        elapsed_before <- result$elapsed_seconds
    } else {
        values <- matrix(
            NA_real_,
            nrow = n_draws,
            ncol = length(grid_sizes),
            dimnames = list(NULL, column_names)
        )
        elapsed_before <- 0
    }

    pending <- which(!apply(values, 1L, function(x) all(is.finite(x))))
    started <- Sys.time()
    completed_at_start <- n_draws - length(pending)
    chib_log(
        "lambda-grid", "start: draws=", n_draws,
        ", grids=", paste(grid_sizes, collapse = "/"),
        ", workers=", workers,
        ", completed=", completed_at_start
    )

    if (length(pending) > 0L) {
        batches <- split(
            pending,
            ceiling(seq_along(pending) / as.integer(progress_chunk_size))
        )
        for (batch in batches) {
            evaluator <- function(index) {
                log_collapsed_lambda_ordinate_grids(
                    theta_star,
                    draws[[index]],
                    regime,
                    T,
                    y,
                    sampler_context,
                    grid_sizes
                )
            }
            batch_values <- if (workers == 1L) {
                lapply(batch, evaluator)
            } else {
                parallel::mclapply(
                    batch,
                    evaluator,
                    mc.cores = min(workers, length(batch)),
                    mc.preschedule = TRUE,
                    mc.set.seed = FALSE
                )
            }
            batch_values <- do.call(rbind, batch_values)
            if (!is.matrix(batch_values) || nrow(batch_values) != length(batch) ||
                any(!is.finite(batch_values))) {
                stop("Parallel lambda-grid evaluation returned invalid values")
            }
            values[batch, ] <- batch_values
            elapsed <- elapsed_before + as.numeric(difftime(
                Sys.time(),
                started,
                units = "secs"
            ))
            chib_atomic_save_rds(
                list(
                    complete = FALSE,
                    grid_sizes = as.integer(grid_sizes),
                    values = values,
                    workers = workers,
                    elapsed_seconds = elapsed
                ),
                result_path,
                compress = FALSE
            )

            completed <- sum(apply(values, 1L, function(x) all(is.finite(x))))
            session_elapsed <- as.numeric(difftime(Sys.time(), started, units = "secs"))
            rate <- (completed - completed_at_start) /
                max(session_elapsed, .Machine$double.eps)
            eta <- (n_draws - completed) / max(rate, .Machine$double.eps)
            chib_log(
                "lambda-grid", "draws ", completed, "/", n_draws,
                " (", sprintf("%.1f", 100 * completed / n_draws), "%)",
                "; elapsed=", chib_elapsed(elapsed),
                "; rate=", sprintf("%.3f", rate), " draws/s",
                "; ETA=", chib_elapsed(eta)
            )
        }
    }

    summaries <- lapply(seq_along(grid_sizes), function(index) {
        summarize_log_weights(values[, index], diagnostic_chunk_size)
    })
    names(summaries) <- column_names
    result <- list(
        complete = TRUE,
        grid_sizes = as.integer(grid_sizes),
        values = values,
        summaries = summaries,
        workers = workers,
        elapsed_seconds = elapsed_before + as.numeric(difftime(
            Sys.time(),
            started,
            units = "secs"
        ))
    )
    chib_atomic_save_rds(result, result_path, compress = "gzip")
    result
}

ordinate_diagnostic_row <- function(block, summary, grid_size = NA_integer_) {
    data.frame(
        block = block,
        grid_size = grid_size,
        log_ordinate = summary$log_mean,
        weight_ess = summary$weight_ess,
        maximum_weight_share = summary$maximum_weight_share,
        chunk_log_mean_mcse = summary$chunk_log_mean_mcse,
        minimum_log_density = summary$minimum,
        median_log_density = summary$median,
        maximum_log_density = summary$maximum,
        stringsAsFactors = FALSE
    )
}
