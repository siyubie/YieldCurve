read_tuned_q_chib_settings <- function(path) {
    settings <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
    integer_fields <- c(
        "workers",
        "checkpoint_every",
        "progress_every",
        "diagnostic_chunk_size",
        "ordinate_progress_chunk_size",
        "lambda_integration_subdivisions",
        "lambda_mode_scout_size"
    )
    required <- c(integer_fields, "lambda_integration_rel_tol")
    if (nrow(settings) != 1L) {
        stop("Chib settings must contain exactly one row")
    }
    missing <- setdiff(required, names(settings))
    if (length(missing) > 0L) {
        stop("Missing Chib setting(s): ", paste(missing, collapse = ", "))
    }
    values <- lapply(integer_fields, function(name) {
        as.integer(settings[[name]][[1L]])
    })
    names(values) <- integer_fields
    if (any(!is.finite(unlist(values))) || any(unlist(values) < 1L)) {
        stop("Every integer Chib setting must be positive")
    }
    values$lambda_integration_rel_tol <- as.numeric(
        settings$lambda_integration_rel_tol[[1L]]
    )
    if (!is.finite(values$lambda_integration_rel_tol) ||
        values$lambda_integration_rel_tol <= 0 ||
        values$lambda_integration_rel_tol >= 1) {
        stop("lambda_integration_rel_tol must lie strictly between zero and one")
    }
    if (values$lambda_mode_scout_size < 11L ||
        values$lambda_mode_scout_size %% 2L == 0L) {
        stop("lambda_mode_scout_size must be an odd integer of at least 11")
    }
    values
}

read_tuned_macro_q_proposal <- function(path) {
    proposal <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
    columns <- c(
        "global_scale",
        "relative_scale_CUMFNS",
        "relative_scale_FEDFUNDS",
        "relative_scale_PCEPI_PC1"
    )
    if (nrow(proposal) != 1L || !all(columns %in% names(proposal))) {
        stop("The macro-Q proposal file must contain one complete row")
    }
    global_scale <- as.numeric(proposal$global_scale[[1L]])
    relative_scale <- as.numeric(unlist(proposal[1L, columns[-1L]]))
    if (!isTRUE(all.equal(global_scale, 0.5, tolerance = 1e-15)) ||
        !isTRUE(all.equal(relative_scale, c(1, 0.8, 0.5), tolerance = 1e-15))) {
        stop("This experiment requires s=0.5 and L0=diag(1,0.8,0.5)")
    }
    list(
        global_scale = global_scale,
        relative_scale = relative_scale,
        proposal_sd = global_scale * relative_scale
    )
}

macro_q_subset_log_prior_eta <- function(eta, sampler_context) {
    if (length(eta) == 0L || any(!is.finite(eta))) return(-Inf)
    q <- exp(eta)
    if (any(!is.finite(q)) || any(q <= 0)) return(-Inf)
    sum(vapply(q, function(value) {
        log_inverse_gamma_density(
            value,
            sampler_context$alpha,
            sampler_context$beta
        )
    }, numeric(1L))) + sum(eta)
}

replace_q_subset <- function(Q, indices, values) {
    q_diag <- diag(Q)
    if (length(indices) != length(values) ||
        any(!is.finite(values)) || any(values <= 0)) {
        stop("Invalid Q-subset replacement")
    }
    q_diag[indices] <- values
    diag(q_diag, nrow = length(q_diag), ncol = length(q_diag))
}

collapsed_macro_q_subset_log_target <- function(
    eta,
    Q,
    free_macro_indices,
    Hlist,
    Alist,
    mulist,
    lambda_value,
    regime,
    T,
    y,
    sampler_context
) {
    log_prior <- macro_q_subset_log_prior_eta(eta, sampler_context)
    if (!is.finite(log_prior)) return(-Inf)
    proposed_Q <- replace_q_subset(Q, free_macro_indices, exp(eta))
    log_likelihood <- KalmanLogLik(
        sampler_context$F0,
        sampler_context$P0,
        sampler_context$init_A,
        Hlist,
        proposed_Q,
        Alist,
        mulist,
        regime,
        def_lambda(lambda_value),
        T,
        y
    )
    as.numeric(log_likelihood + log_prior)
}

sample_macro_q_subset_collapsed_mh <- function(
    Q,
    current_log_likelihood,
    free_macro_indices,
    proposal_sd,
    Hlist,
    Alist,
    mulist,
    lambda_value,
    regime,
    T,
    y,
    sampler_context
) {
    dimension <- length(free_macro_indices)
    if (dimension < 1L || length(proposal_sd) != dimension ||
        any(!is.finite(proposal_sd)) || any(proposal_sd <= 0)) {
        stop("Free macro-Q indices and proposal SDs are inconsistent")
    }
    if (!is.finite(current_log_likelihood)) {
        stop("Current Kalman log likelihood must be finite")
    }
    eta_current <- log(diag(Q)[free_macro_indices])
    eta_proposed <- eta_current + proposal_sd * stats::rnorm(dimension)
    current_log_target <- current_log_likelihood +
        macro_q_subset_log_prior_eta(eta_current, sampler_context)
    proposed_log_target <- collapsed_macro_q_subset_log_target(
        eta = eta_proposed,
        Q = Q,
        free_macro_indices = free_macro_indices,
        Hlist = Hlist,
        Alist = Alist,
        mulist = mulist,
        lambda_value = lambda_value,
        regime = regime,
        T = T,
        y = y,
        sampler_context = sampler_context
    )
    log_accept_ratio <- proposed_log_target - current_log_target
    accepted <- is.finite(log_accept_ratio) &&
        log(stats::runif(1L)) < min(0, log_accept_ratio)
    list(
        Q = if (accepted) {
            replace_q_subset(Q, free_macro_indices, exp(eta_proposed))
        } else {
            Q
        },
        log_likelihood = if (accepted) {
            proposed_log_target -
                macro_q_subset_log_prior_eta(eta_proposed, sampler_context)
        } else {
            current_log_likelihood
        },
        accepted = accepted,
        log_accept_ratio = as.numeric(log_accept_ratio)
    )
}

one_gibbs_step_tuned_split_q <- function(
    state,
    spec,
    q_star,
    macro_indices,
    macro_proposal_sd,
    sampler_context,
    regime,
    T,
    y,
    lambda_proposal_variance
) {
    state$Q <- set_fixed_q_diagonal(state$Q, q_star, spec$fixed_indices)
    free_macro_indices <- intersect(spec$free_indices, macro_indices)
    macro_positions <- match(free_macro_indices, macro_indices)
    if (length(free_macro_indices) < 1L || anyNA(macro_positions)) {
        stop("Every macro reduced chain must contain a free macro-Q subvector")
    }
    stage_seconds <- c(
        collapsed_mu = 0,
        collapsed_lambda = 0,
        collapsed_macro_q = 0,
        ffbs = 0,
        H_A = 0
    )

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

    started <- proc.time()[[3L]]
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
    stage_seconds[["collapsed_lambda"]] <- proc.time()[[3L]] - started

    started <- proc.time()[[3L]]
    macro_draw <- sample_macro_q_subset_collapsed_mh(
        Q = state$Q,
        current_log_likelihood = lambda_draw$log_target,
        free_macro_indices = free_macro_indices,
        proposal_sd = macro_proposal_sd[macro_positions],
        Hlist = state$Hlist,
        Alist = state$Alist,
        mulist = state$mulist,
        lambda_value = state$lambda,
        regime = regime,
        T = T,
        y = y,
        sampler_context = sampler_context
    )
    state$Q <- macro_draw$Q
    stage_seconds[["collapsed_macro_q"]] <- proc.time()[[3L]] - started

    started <- proc.time()[[3L]]
    ffbs_result <- FFBS(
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
    state$F_path <- ffbs_result$F
    state$F_pre <- ffbs_result$F_pre
    stage_seconds[["ffbs"]] <- proc.time()[[3L]] - started

    started <- proc.time()[[3L]]
    state$Hlist <- sample_H_given_F_A(
        state$F_path,
        state$F_pre,
        state$Alist,
        regime,
        sampler_context
    )
    state$Alist <- sample_A_given_F_H(
        state$F_path,
        state$Hlist,
        regime,
        sampler_context
    )
    stage_seconds[["H_A"]] <- proc.time()[[3L]] - started
    state$Q <- set_fixed_q_diagonal(state$Q, q_star, spec$fixed_indices)

    list(
        state = state,
        forward_filter_loglik = as.numeric(ffbs_result$forward_filter_loglik),
        lambda_accepted = isTRUE(lambda_draw$accepted),
        macro_q_accepted = isTRUE(macro_draw$accepted),
        stage_seconds = stage_seconds
    )
}

run_tuned_split_q_reduced_chain <- function(
    spec,
    theta_star,
    initial_draw,
    macro_indices,
    macro_proposal_sd,
    M,
    burnin,
    mcmc_step,
    regime,
    T,
    y,
    lambda_proposal_variance,
    rng_seed,
    sampler_context,
    result_path,
    checkpoint_every,
    progress_every
) {
    M <- as.integer(M)
    burnin <- as.integer(burnin)
    mcmc_step <- as.integer(mcmc_step)
    n_total <- burnin + M * mcmc_step
    retained_iterations <- make_retained_indices(M, burnin, mcmc_step)
    q_star <- diag(theta_star$Q)
    free_macro_indices <- intersect(spec$free_indices, macro_indices)
    macro_positions <- match(free_macro_indices, macro_indices)
    expected_config <- list(
        version = 2L,
        algorithm = "latent_presample_state_v1",
        method = "collapsed_free_macro_q_then_ffbs",
        block = spec$block,
        observed_name = spec$observed_name,
        target_index = as.integer(spec$target_index),
        fixed_indices = as.integer(spec$fixed_indices),
        fixed_values = as.numeric(q_star[spec$fixed_indices]),
        free_macro_indices = as.integer(free_macro_indices),
        free_macro_proposal_sd = as.numeric(macro_proposal_sd[macro_positions]),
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
            stop("Reduced-chain checkpoint does not match ", spec$block)
        }
        if (isTRUE(saved$complete)) {
            split_q_log(spec$block, "loading completed reduced chain")
            return(saved)
        }
        state <- saved$state
        records <- saved$records
        retained_pos <- saved$retained_pos
        start_iter <- saved$iter + 1L
        elapsed_before <- saved$elapsed_seconds
        stage_totals <- saved$stage_totals
        lambda_accepted <- saved$lambda_accepted
        macro_accepted <- saved$macro_accepted
        proposed <- saved$proposed
        assign(".Random.seed", saved$rng_state, envir = .GlobalEnv)
        split_q_log(spec$block, "resuming after iteration ", saved$iter, "/", n_total)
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
        state$Q <- set_fixed_q_diagonal(state$Q, q_star, spec$fixed_indices)
        records <- matrix(
            NA_real_,
            nrow = M,
            ncol = 8L,
            dimnames = list(NULL, c(
                "log_density", "q_draw", "sse", "conditional_mean",
                "conditional_sd", "standardized_q_star", "lambda",
                "forward_filter_loglik"
            ))
        )
        retained_pos <- 1L
        start_iter <- 1L
        elapsed_before <- 0
        stage_totals <- c(
            collapsed_mu = 0,
            collapsed_lambda = 0,
            collapsed_macro_q = 0,
            ffbs = 0,
            H_A = 0
        )
        lambda_accepted <- 0L
        macro_accepted <- 0L
        proposed <- 0L
    }

    segment_started <- proc.time()[[3L]]
    segment_start_iter <- start_iter - 1L
    split_q_log(
        spec$block,
        "reduced chain start: total=", n_total,
        ", burnin=", burnin,
        ", retained=", M,
        ", fixed_indices=", paste(spec$fixed_indices, collapse = ","),
        ", free_macro_indices=", paste(free_macro_indices, collapse = ","),
        ", free_proposal_sd=",
        paste(macro_proposal_sd[macro_positions], collapse = ","),
        ", rng_seed=", rng_seed
    )

    if (start_iter <= n_total) {
        for (iter in seq.int(start_iter, n_total)) {
            step <- one_gibbs_step_tuned_split_q(
                state = state,
                spec = spec,
                q_star = q_star,
                macro_indices = macro_indices,
                macro_proposal_sd = macro_proposal_sd,
                sampler_context = sampler_context,
                regime = regime,
                T = T,
                y = y,
                lambda_proposal_variance = lambda_proposal_variance
            )
            state <- step$state
            stage_totals <- stage_totals + step$stage_seconds
            proposed <- proposed + 1L
            lambda_accepted <- lambda_accepted + as.integer(step$lambda_accepted)
            macro_accepted <- macro_accepted + as.integer(step$macro_q_accepted)

            if (retained_pos <= M &&
                iter == retained_iterations[[retained_pos]]) {
                records[retained_pos, ] <- make_q_ordinate_record(
                    state,
                    spec$target_index,
                    q_star,
                    regime,
                    y,
                    sampler_context,
                    step$forward_filter_loglik
                )
                retained_pos <- retained_pos + 1L
            }

            elapsed <- elapsed_before + proc.time()[[3L]] - segment_started
            if (iter %% as.integer(progress_every) == 0L || iter == n_total) {
                completed_segment <- iter - segment_start_iter
                segment_elapsed <- proc.time()[[3L]] - segment_started
                rate <- completed_segment / max(segment_elapsed, .Machine$double.eps)
                eta <- (n_total - iter) / max(rate, .Machine$double.eps)
                split_q_log(
                    spec$block,
                    "iteration ", iter, "/", n_total,
                    " (", sprintf("%.1f", 100 * iter / n_total), "%)",
                    "; elapsed=", split_q_elapsed(elapsed),
                    "; rate=", sprintf("%.3f", rate), " iter/s",
                    "; ETA=", split_q_elapsed(eta),
                    "; lambda_acceptance=",
                    sprintf("%.4f", lambda_accepted / proposed),
                    "; macro_q_acceptance=",
                    sprintf("%.4f", macro_accepted / proposed)
                )
            }

#            if (iter %% as.integer(checkpoint_every) == 0L || iter == n_total) {  # Update 2026-11-15: Disable macro-Q reduced-chain checkpoint output; retain in-memory records for ordinate calculations.
#                split_q_atomic_save_rds(
#                    list(
#                        complete = FALSE,
#                        config = expected_config,
#                        iter = as.integer(iter),
#                        state = state,
#                        records = records,
#                        retained_pos = as.integer(retained_pos),
#                        elapsed_seconds = as.numeric(elapsed),
#                        stage_totals = stage_totals,
#                        lambda_accepted = lambda_accepted,
#                        macro_accepted = macro_accepted,
#                        proposed = proposed,
#                        rng_state = get(".Random.seed", envir = .GlobalEnv)
#                    ),
#                    result_path,
#                    compress = FALSE
#                )
#            }
        }
    }

    if (retained_pos != M + 1L || any(!is.finite(records))) {
        stop("Reduced chain did not retain all records for ", spec$block)
    }
    elapsed_total <- elapsed_before + proc.time()[[3L]] - segment_started
    final_q <- diag(state$Q)
    maximum_fixed_error <- if (length(spec$fixed_indices) == 0L) {
        0
    } else {
        max(abs(final_q[spec$fixed_indices] - q_star[spec$fixed_indices]))
    }
    result <- list(
        complete = TRUE,
        config = expected_config,
        records = records,
        diagnostics = list(
            lambda_acceptance = lambda_accepted / proposed,
            macro_q_acceptance = macro_accepted / proposed,
            retained_draws = M,
            maximum_final_fixed_q_error = maximum_fixed_error
        ),
        timing = list(
            elapsed_seconds = as.numeric(elapsed_total),
            stage_seconds = stage_totals
        )
    )
#    split_q_atomic_save_rds(result, result_path, compress = "gzip")  # Update 2026-11-15: Disable completed macro-Q reduced-chain output; retain the returned result and ordinate outputs.
    split_q_log(
        spec$block,
        "reduced chain complete; elapsed=", split_q_elapsed(elapsed_total),
        "; lambda_acceptance=",
        sprintf("%.4f", result$diagnostics$lambda_acceptance),
        "; macro_q_acceptance=",
        sprintf("%.4f", result$diagnostics$macro_q_acceptance),
        "; maximum_final_fixed_q_error=",
        format(maximum_fixed_error, scientific = TRUE)
    )
    result
}

minimal_tuned_downstream_draw <- function(block, state) {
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
            F_path = state$F_path,
            Q = state$Q,
            mulist = state$mulist,
            lambda_current = state$lambda
        ),
        A = list(F_path = state$F_path, Hlist = state$Hlist),
        stop("Unsupported downstream reduced-chain block: ", block)
    )
}

run_tuned_downstream_reduced_chain <- function(
    block,
    theta_star,
    initial_draw,
    fixed_blocks,
    M,
    burnin,
    mcmc_step,
    regime,
    T,
    y,
    lambda_proposal_variance,
    rng_seed,
    sampler_context,
    result_path,
    checkpoint_every,
    progress_every
) {
    M <- as.integer(M)
    burnin <- as.integer(burnin)
    mcmc_step <- as.integer(mcmc_step)
    n_total <- burnin + M * mcmc_step
    retained_iterations <- make_retained_indices(M, burnin, mcmc_step)
    expected_config <- list(
        version = 3L,
        algorithm = "latent_presample_state_v1",
        method = "tuned_downstream_with_F_for_lambda_ordinate",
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
            stop("Downstream checkpoint does not match block ", block)
        }
        if (isTRUE(saved$complete)) {
            split_q_log(block, "loading completed downstream reduced chain")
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
        split_q_log(block, "resuming after iteration ", saved$iter, "/", n_total)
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
    split_q_log(
        block,
        "downstream reduced chain start: total=", n_total,
        ", burnin=", burnin,
        ", retained=", M,
        ", fixed=", paste(fixed_blocks, collapse = ","),
        ", rng_seed=", rng_seed
    )

    if (start_iter <= n_total) {
        for (iter in seq.int(start_iter, n_total)) {
            step <- one_gibbs_step_tuned_chib(
                state = state,
                sampler_context = sampler_context,
                regime = regime,
                T = T,
                y = y,
                lambda_proposal_variance = lambda_proposal_variance,
                fixed_blocks = fixed_blocks,
                theta_fixed = theta_star
            )
            state <- step$state
            stage_totals <- stage_totals + step$stage_seconds
            if (!is.na(step$lambda_accepted)) {
                proposed <- proposed + 1L
                accepted <- accepted + as.integer(step$lambda_accepted)
            }

            if (retained_pos <= M &&
                iter == retained_iterations[[retained_pos]]) {
                draws[[retained_pos]] <- minimal_tuned_downstream_draw(block, state)
                retained_pos <- retained_pos + 1L
            }

            elapsed <- elapsed_before + proc.time()[[3L]] - segment_started
            if (iter %% as.integer(progress_every) == 0L || iter == n_total) {
                completed_segment <- iter - segment_start_iter
                segment_elapsed <- proc.time()[[3L]] - segment_started
                rate <- completed_segment / max(segment_elapsed, .Machine$double.eps)
                eta <- (n_total - iter) / max(rate, .Machine$double.eps)
                acceptance <- if (proposed == 0L) NA_real_ else accepted / proposed
                split_q_log(
                    block,
                    "iteration ", iter, "/", n_total,
                    " (", sprintf("%.1f", 100 * iter / n_total), "%)",
                    "; elapsed=", split_q_elapsed(elapsed),
                    "; rate=", sprintf("%.3f", rate), " iter/s",
                    "; ETA=", split_q_elapsed(eta),
                    "; lambda_acceptance=", sprintf("%.4f", acceptance)
                )
            }

#            if (iter %% as.integer(checkpoint_every) == 0L || iter == n_total) {  # Update 2026-11-15: Disable H, mu, lambda and A reduced-chain checkpoint output; retain in-memory draws.
#                chib_atomic_save_rds(
#                    list(
#                        complete = FALSE,
#                        config = expected_config,
#                        iter = as.integer(iter),
#                        state = state,
#                        draws = draws,
#                        retained_pos = as.integer(retained_pos),
#                        elapsed_seconds = as.numeric(elapsed),
#                        stage_totals = stage_totals,
#                        accepted = accepted,
#                        proposed = proposed,
#                        rng_state = get(".Random.seed", envir = .GlobalEnv)
#                    ),
#                    result_path,
#                    compress = FALSE
#                )
#            }
        }
    }

    if (retained_pos != M + 1L || any(vapply(draws, is.null, logical(1L)))) {
        stop("Downstream reduced chain did not retain all draws for ", block)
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
#    chib_atomic_save_rds(result, result_path, compress = "gzip")  # Update 2026-11-15: Disable completed H, mu, lambda and A reduced-chain output; retain returned results and ordinate outputs.
    split_q_log(
        block,
        "downstream reduced chain complete; elapsed=",
        split_q_elapsed(elapsed_total)
    )
    result
}

# Evaluate log p(lambda_star | F, Q, mu, y). The Uniform prior is included in
# log_lambda_conditional_kernel(), and adaptive quadrature supplies its exact
# one-dimensional normalizing constant up to the requested numerical tolerance.
log_complete_lambda_ordinate_draw <- function(
    lambda_star,
    draw,
    regime,
    y,
    relative_tolerance,
    subdivisions,
    mode_scout_size,
    sampler_context
) {
    required <- c("F_path", "Q", "mulist", "lambda_current")
    missing <- required[!required %in% names(draw)]
    if (length(missing) > 0L) {
        stop("Lambda ordinate draw is missing: ", paste(missing, collapse = ", "))
    }
    kernel <- function(lambda_value) {
        log_lambda_conditional_kernel(
            lambda_value = lambda_value,
            F_path = draw$F_path,
            Q = draw$Q,
            mulist = draw$mulist,
            regime = regime,
            y = y,
            sampler_context = sampler_context
        )
    }
    lower <- sampler_context$lower_unif
    upper <- sampler_context$upper_unif
    scout_grid <- seq(lower, upper, length.out = as.integer(mode_scout_size))
    scout_values <- vapply(scout_grid, kernel, numeric(1L))
    local_maxima <- which(
        scout_values >= c(-Inf, scout_values[-length(scout_values)]) &
        scout_values >= c(scout_values[-1L], -Inf)
    )
    step <- (upper - lower) / (length(scout_grid) - 1L)
    anchors <- c(lambda_star, draw$lambda_current)
    anchor_indices <- pmax(
        1L,
        pmin(length(scout_grid), round((anchors - lower) / step) + 1L)
    )
    candidate_indices <- unique(c(local_maxima, anchor_indices))
    candidate_modes <- vapply(candidate_indices, function(index) {
        interval <- c(
            scout_grid[max(1L, index - 1L)],
            scout_grid[min(length(scout_grid), index + 1L)]
        )
        if (interval[[1L]] == interval[[2L]]) return(interval[[1L]])
        stats::optimize(
            function(value) -kernel(value),
            interval = interval,
            tol = 1e-10
        )$minimum
    }, numeric(1L))
    whole_interval_mode <- stats::optimize(
        function(value) -kernel(value),
        interval = c(lower, upper),
        tol = 1e-10
    )$minimum
    candidate_modes <- sort(unique(c(
        candidate_modes,
        whole_interval_mode,
        lower,
        upper
    )))
    candidate_values <- vapply(candidate_modes, kernel, numeric(1L))
    log_scale <- max(candidate_values)
    if (!is.finite(log_scale)) {
        stop("Unable to locate a finite complete-conditional lambda mode")
    }
    scaled_kernel <- function(values) {
        exp(vapply(values, kernel, numeric(1L)) - log_scale)
    }
    boundaries <- sort(unique(c(lower, candidate_modes, upper)))
    interval_values <- vapply(seq_len(length(boundaries) - 1L), function(index) {
        left <- boundaries[[index]]
        right <- boundaries[[index + 1L]]
        if (right <= left) return(0)
        stats::integrate(
            scaled_kernel,
            lower = left,
            upper = right,
            subdivisions = as.integer(subdivisions),
            rel.tol = relative_tolerance,
            abs.tol = .Machine$double.eps,
            stop.on.error = TRUE
        )$value
    }, numeric(1L))
    integral <- sum(interval_values)
    if (!is.finite(integral) || integral <= 0) {
        stop("Adaptive complete-conditional lambda integral is invalid")
    }
    as.numeric(kernel(lambda_star) - (log_scale + log(integral)))
}

# The strict adaptive integral above is the verified primary implementation.
# QUADPACK can occasionally report an extrapolation-table roundoff condition
# even when the scaled integrand is numerically resolved. In that one specific
# case, repeat the same normalized integral over mode-separated subintervals
# and accept the returned numerical value. Other integration errors propagate.
strict_log_complete_lambda_ordinate_draw <-
    log_complete_lambda_ordinate_draw

roundoff_log_complete_lambda_ordinate_draw <- function(
    lambda_star,
    draw,
    regime,
    y,
    relative_tolerance,
    subdivisions,
    mode_scout_size,
    sampler_context
) {
    required <- c("F_path", "Q", "mulist", "lambda_current")
    missing <- required[!required %in% names(draw)]
    if (length(missing) > 0L) {
        stop("Lambda ordinate draw is missing: ", paste(missing, collapse = ", "))
    }
    kernel <- function(lambda_value) {
        log_lambda_conditional_kernel(
            lambda_value = lambda_value,
            F_path = draw$F_path,
            Q = draw$Q,
            mulist = draw$mulist,
            regime = regime,
            y = y,
            sampler_context = sampler_context
        )
    }
    lower <- sampler_context$lower_unif
    upper <- sampler_context$upper_unif
    scout_grid <- seq(lower, upper, length.out = as.integer(mode_scout_size))
    scout_values <- vapply(scout_grid, kernel, numeric(1L))
    local_maxima <- which(
        scout_values >= c(-Inf, scout_values[-length(scout_values)]) &
        scout_values >= c(scout_values[-1L], -Inf)
    )
    step <- (upper - lower) / (length(scout_grid) - 1L)
    anchors <- c(lambda_star, draw$lambda_current)
    anchor_indices <- pmax(
        1L,
        pmin(length(scout_grid), round((anchors - lower) / step) + 1L)
    )
    candidate_indices <- unique(c(local_maxima, anchor_indices))
    candidate_modes <- vapply(candidate_indices, function(index) {
        interval <- c(
            scout_grid[max(1L, index - 1L)],
            scout_grid[min(length(scout_grid), index + 1L)]
        )
        if (interval[[1L]] == interval[[2L]]) return(interval[[1L]])
        stats::optimize(
            function(value) -kernel(value),
            interval = interval,
            tol = 1e-10
        )$minimum
    }, numeric(1L))
    whole_interval_mode <- stats::optimize(
        function(value) -kernel(value),
        interval = c(lower, upper),
        tol = 1e-10
    )$minimum
    candidate_modes <- sort(unique(c(
        candidate_modes, whole_interval_mode, lower, upper
    )))
    candidate_values <- vapply(candidate_modes, kernel, numeric(1L))
    log_scale <- max(candidate_values)
    if (!is.finite(log_scale)) {
        stop("Unable to locate a finite complete-conditional lambda mode")
    }
    scaled_kernel <- function(values) {
        exp(vapply(values, kernel, numeric(1L)) - log_scale)
    }
    boundaries <- sort(unique(c(lower, candidate_modes, upper)))
    interval_values <- vapply(seq_len(length(boundaries) - 1L), function(index) {
        left <- boundaries[[index]]
        right <- boundaries[[index + 1L]]
        if (right <= left) return(0)
        stats::integrate(
            scaled_kernel,
            lower = left,
            upper = right,
            subdivisions = as.integer(subdivisions),
            rel.tol = relative_tolerance,
            abs.tol = .Machine$double.eps,
            stop.on.error = FALSE
        )$value
    }, numeric(1L))
    integral <- sum(interval_values)
    if (!is.finite(integral) || integral <= 0) {
        stop("Adaptive complete-conditional lambda integral is invalid")
    }
    as.numeric(kernel(lambda_star) - (log_scale + log(integral)))
}

log_complete_lambda_ordinate_draw <- function(
    lambda_star,
    draw,
    regime,
    y,
    relative_tolerance,
    subdivisions,
    mode_scout_size,
    sampler_context
) {
    tryCatch(
        strict_log_complete_lambda_ordinate_draw(
            lambda_star = lambda_star,
            draw = draw,
            regime = regime,
            y = y,
            relative_tolerance = relative_tolerance,
            subdivisions = subdivisions,
            mode_scout_size = mode_scout_size,
            sampler_context = sampler_context
        ),
        error = function(error) {
            if (!identical(
                conditionMessage(error),
                "roundoff error is detected in the extrapolation table"
            )) {
                stop(error)
            }
            roundoff_log_complete_lambda_ordinate_draw(
                lambda_star = lambda_star,
                draw = draw,
                regime = regime,
                y = y,
                relative_tolerance = relative_tolerance,
                subdivisions = subdivisions,
                mode_scout_size = mode_scout_size,
                sampler_context = sampler_context
            )
        }
    )
}
