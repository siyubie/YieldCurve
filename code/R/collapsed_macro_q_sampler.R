macro_q_specification <- function(observed_names) {
    # Original hard-coded macro specification retained for reference:
    # macro_names <- c("CUMFNS", "FEDFUNDS", "PCEPI_PC1")
    # macro_indices <- match(macro_names, observed_names)
    # if (anyNA(macro_indices)) {
    #     stop("Unable to locate all three macro Q components")
    # }
    # yield_indices <- setdiff(seq_along(observed_names), macro_indices)
    # if (length(observed_names) != 16L || length(yield_indices) != 13L) {
    #     stop("This experiment requires 13 yield and 3 macro Q components")
    # }

    if (length(observed_names) != 16L) {
        stop("This experiment requires 13 yield and 3 macro Q components")
    }
    yield_indices <- 1:13
    macro_indices <- 14:16
    macro_names <- as.character(observed_names[macro_indices])

    list(
        macro_names = macro_names,
        macro_indices = as.integer(macro_indices),
        yield_indices = as.integer(yield_indices)
    )
}

replace_macro_q <- function(Q, macro_indices, macro_q) {
    q_diag <- diag(Q)
    if (length(macro_indices) != length(macro_q)) {
        stop("macro_indices and macro_q must have the same length")
    }
    if (any(!is.finite(macro_q)) || any(macro_q <= 0)) {
        stop("Every proposed macro variance must be positive and finite")
    }
    q_diag[macro_indices] <- macro_q
    diag(q_diag, nrow = length(q_diag), ncol = length(q_diag))
}

macro_q_log_prior_eta <- function(eta, sampler_context) {
    if (length(eta) != 3L || any(!is.finite(eta))) return(-Inf)
    q <- exp(eta)
    if (any(!is.finite(q)) || any(q <= 0)) return(-Inf)
    sum(vapply(
        q,
        function(value) {
            log_inverse_gamma_density(
                value,
                sampler_context$alpha,
                sampler_context$beta
            )
        },
        numeric(1L)
    )) + sum(eta)
}

collapsed_macro_q_log_target <- function(
    eta,
    Hlist,
    Q,
    Alist,
    mulist,
    lambda_value,
    regime,
    T,
    y,
    macro_indices,
    sampler_context
) {
    log_prior_eta <- macro_q_log_prior_eta(eta, sampler_context)
    if (!is.finite(log_prior_eta)) return(-Inf)
    proposed_Q <- replace_macro_q(Q, macro_indices, exp(eta))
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
    as.numeric(log_likelihood + log_prior_eta)
}

sample_macro_q_collapsed_mh <- function(
    Q,
    current_log_likelihood,
    Hlist,
    Alist,
    mulist,
    lambda_value,
    regime,
    T,
    y,
    macro_indices,
    proposal_scale,
    proposal_factor,
    sampler_context
) {
    if (!is.finite(current_log_likelihood)) {
        stop("Current Kalman log likelihood must be finite")
    }
    if (!is.finite(proposal_scale) || proposal_scale <= 0) {
        stop("Macro-Q proposal scale must be positive")
    }
    if (!identical(dim(proposal_factor), c(3L, 3L)) ||
        any(!is.finite(proposal_factor))) {
        stop("Macro-Q proposal factor must be a finite 3 by 3 matrix")
    }

    eta_current <- log(diag(Q)[macro_indices])
    proposal_noise <- as.numeric(proposal_factor %*% stats::rnorm(3L))
    eta_proposed <- eta_current + proposal_scale * proposal_noise
    current_log_target <- current_log_likelihood +
        macro_q_log_prior_eta(eta_current, sampler_context)
    proposed_log_target <- collapsed_macro_q_log_target(
        eta = eta_proposed,
        Hlist = Hlist,
        Q = Q,
        Alist = Alist,
        mulist = mulist,
        lambda_value = lambda_value,
        regime = regime,
        T = T,
        y = y,
        macro_indices = macro_indices,
        sampler_context = sampler_context
    )
    log_accept_ratio <- proposed_log_target - current_log_target
    accepted <- is.finite(log_accept_ratio) &&
        log(stats::runif(1L)) < min(0, log_accept_ratio)

    list(
        Q = if (accepted) {
            replace_macro_q(Q, macro_indices, exp(eta_proposed))
        } else {
            Q
        },
        log_likelihood = if (accepted) {
            proposed_log_target - macro_q_log_prior_eta(
                eta_proposed,
                sampler_context
            )
        } else {
            current_log_likelihood
        },
        accepted = accepted,
        log_accept_ratio = as.numeric(log_accept_ratio),
        eta_proposal_jump = as.numeric(eta_proposed - eta_current),
        eta_actual_jump = if (accepted) {
            as.numeric(eta_proposed - eta_current)
        } else {
            rep(0, 3L)
        }
    )
}

sample_yield_q_given_f <- function(
    Q,
    F_path,
    mulist,
    lambda_value,
    regime,
    y,
    yield_indices,
    sampler_context
) {
    params <- build_Q_conditional_params(
        F_path,
        mulist,
        lambda_value,
        regime,
        y,
        sampler_context
    )
    q_diag <- diag(Q)
    q_diag[yield_indices] <- 1 / stats::rgamma(
        length(yield_indices),
        shape = params$shape[yield_indices],
        rate = params$rate[yield_indices]
    )
    if (any(!is.finite(q_diag)) || any(q_diag <= 0)) {
        stop("Yield-Q update produced an invalid diagonal element")
    }
    diag(q_diag, nrow = length(q_diag), ncol = length(q_diag))
}

one_gibbs_step_collapsed_macro_q <- function(
    state,
    sampler_context,
    regime,
    T,
    y,
    lambda_proposal_variance,
    q_spec,
    macro_q_proposal_scale,
    macro_q_proposal_factor
) {
    stage_seconds <- c(
        collapsed_mu = 0,
        collapsed_lambda = 0,
        collapsed_macro_q = 0,
        ffbs = 0,
        yield_q_h_a = 0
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
    macro_q_draw <- sample_macro_q_collapsed_mh(
        Q = state$Q,
        current_log_likelihood = lambda_draw$log_target,
        Hlist = state$Hlist,
        Alist = state$Alist,
        mulist = state$mulist,
        lambda_value = state$lambda,
        regime = regime,
        T = T,
        y = y,
        macro_indices = q_spec$macro_indices,
        proposal_scale = macro_q_proposal_scale,
        proposal_factor = macro_q_proposal_factor,
        sampler_context = sampler_context
    )
    state$Q <- macro_q_draw$Q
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
    state$Q <- sample_yield_q_given_f(
        Q = state$Q,
        F_path = state$F_path,
        mulist = state$mulist,
        lambda_value = state$lambda,
        regime = regime,
        y = y,
        yield_indices = q_spec$yield_indices,
        sampler_context = sampler_context
    )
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
    stage_seconds[["yield_q_h_a"]] <- proc.time()[[3L]] - started

    list(
        state = state,
        forward_filter_loglik = as.numeric(ffbs_result$forward_filter_loglik),
        lambda_accepted = lambda_draw$accepted,
        lambda_log_accept_ratio = lambda_draw$log_accept_ratio,
        lambda_proposal_jump = lambda_draw$proposal_jump,
        lambda_actual_jump = lambda_draw$actual_jump,
        macro_q_accepted = macro_q_draw$accepted,
        macro_q_log_accept_ratio = macro_q_draw$log_accept_ratio,
        macro_q_eta_proposal_jump = macro_q_draw$eta_proposal_jump,
        macro_q_eta_actual_jump = macro_q_draw$eta_actual_jump,
        stage_seconds = stage_seconds
    )
}

save_collapsed_macro_q_checkpoint <- function(path, checkpoint) {
    if (is.null(path)) return(invisible(NULL))
    temporary_path <- paste0(path, ".next")
    saveRDS(checkpoint, temporary_path, compress = FALSE)
    if (!file.rename(temporary_path, path)) {
        stop("Unable to atomically replace checkpoint: ", path)
    }
    invisible(NULL)
}

RunCollapsedMacroQChain <- function(
    initial_state,
    sampler_context,
    M,
    burnin,
    mcmc_step,
    regime,
    T,
    y,
    lambda_proposal_variance,
    q_spec,
    macro_q_proposal_scale = 0.1,
    macro_q_proposal_factor = diag(3L),
    rng_seed,
    checkpoint_path = NULL,
    checkpoint_every = 500L,
    progress_every = 250L,
    log_connection = NULL,
    chain_label = "collapsed_macro_q_full"
) {
    M <- as.integer(M)
    burnin <- as.integer(burnin)
    mcmc_step <- as.integer(mcmc_step)
    n_total <- burnin + mcmc_step * M
    retained_iterations <- make_retained_indices(M, burnin, mcmc_step)
    if (M < 1L || burnin < 0L || mcmc_step < 1L) {
        stop("M and mcmc_step must be positive; burnin must be non-negative")
    }
    if (checkpoint_every < 1L || progress_every < 1L) {
        stop("Checkpoint and progress intervals must be positive")
    }

    expected_config <- list(
        version = 2L,
        algorithm = "latent_presample_state_v1",
        M = M,
        burnin = burnin,
        mcmc_step = mcmc_step,
        n_total = n_total,
        lambda_proposal_variance = as.numeric(lambda_proposal_variance),
        macro_q_proposal_scale = as.numeric(macro_q_proposal_scale),
        macro_q_proposal_factor = unname(macro_q_proposal_factor),
        macro_indices = q_spec$macro_indices,
        rng_seed = as.integer(rng_seed)
    )

    if (!is.null(checkpoint_path) && file.exists(checkpoint_path)) {
        checkpoint <- readRDS(checkpoint_path)
        if (!identical(checkpoint$config, expected_config)) {
            stop("Checkpoint configuration does not match the requested chain")
        }
        state <- checkpoint$state
        draws <- checkpoint$draws
        diagnostics <- checkpoint$diagnostics
        retained_pos <- checkpoint$retained_pos
        start_iter <- checkpoint$iter + 1L
        elapsed_before_resume <- checkpoint$elapsed_seconds
        stage_totals <- checkpoint$stage_totals
        lambda_accept_count <- checkpoint$lambda_accept_count
        macro_q_accept_count <- checkpoint$macro_q_accept_count
        proposal_count <- checkpoint$proposal_count
        assign(".Random.seed", checkpoint$rng_state, envir = .GlobalEnv)
        message("[collapsed-macro-q] resume ", chain_label,
                " from iter ", checkpoint$iter, "/", n_total)
    } else {
        set.seed(as.integer(rng_seed))
        state <- initial_state
        draws <- vector("list", M)
        diagnostics <- list(
            forward_filter_loglik = rep(NA_real_, M),
            lambda_accepted = rep(NA, M),
            lambda_log_accept_ratio = rep(NA_real_, M),
            lambda_proposal_jump = rep(NA_real_, M),
            lambda_actual_jump = rep(NA_real_, M),
            macro_q_accepted = rep(NA, M),
            macro_q_log_accept_ratio = rep(NA_real_, M),
            macro_q_eta_proposal_jump = matrix(NA_real_, M, 3L),
            macro_q_eta_actual_jump = matrix(NA_real_, M, 3L)
        )
        retained_pos <- 1L
        start_iter <- 1L
        elapsed_before_resume <- 0
        stage_totals <- c(
            collapsed_mu = 0,
            collapsed_lambda = 0,
            collapsed_macro_q = 0,
            ffbs = 0,
            yield_q_h_a = 0
        )
        lambda_accept_count <- 0L
        macro_q_accept_count <- 0L
        proposal_count <- 0L
    }

    segment_started <- proc.time()[[3L]]
    message(
        "[collapsed-macro-q] start ", chain_label,
        ": total=", n_total,
        ", burnin=", burnin,
        ", retained=", M,
        ", macro_q_scale=", macro_q_proposal_scale
    )
    if (!is.null(log_connection)) flush(log_connection)

    checkpoint_object <- function(iter, elapsed) {
        list(
            config = expected_config,
            iter = iter,
            state = state,
            draws = draws,
            diagnostics = diagnostics,
            retained_pos = retained_pos,
            elapsed_seconds = elapsed,
            stage_totals = stage_totals,
            lambda_accept_count = lambda_accept_count,
            macro_q_accept_count = macro_q_accept_count,
            proposal_count = proposal_count,
            rng_state = get(".Random.seed", envir = .GlobalEnv)
        )
    }

#    if (start_iter == 1L && !is.null(checkpoint_path) &&  # Update 2026-11-15: Disable initial MCMC checkpoint output; keep sampling and final results unchanged.
#        !file.exists(checkpoint_path)) {
#        save_collapsed_macro_q_checkpoint(
#            checkpoint_path,
#            checkpoint_object(0L, elapsed_before_resume)
#        )
#    }

    if (start_iter <= n_total) {
        for (iter in seq.int(start_iter, n_total)) {
            step <- one_gibbs_step_collapsed_macro_q(
                state = state,
                sampler_context = sampler_context,
                regime = regime,
                T = T,
                y = y,
                lambda_proposal_variance = lambda_proposal_variance,
                q_spec = q_spec,
                macro_q_proposal_scale = macro_q_proposal_scale,
                macro_q_proposal_factor = macro_q_proposal_factor
            )
            state <- step$state
            stage_totals <- stage_totals + step$stage_seconds
            proposal_count <- proposal_count + 1L
            lambda_accept_count <- lambda_accept_count +
                as.integer(step$lambda_accepted)
            macro_q_accept_count <- macro_q_accept_count +
                as.integer(step$macro_q_accepted)

            if (retained_pos <= M &&
                iter == retained_iterations[[retained_pos]]) {
                draws[[retained_pos]] <- state_to_draw(state)
                diagnostics$forward_filter_loglik[[retained_pos]] <-
                    step$forward_filter_loglik
                diagnostics$lambda_accepted[[retained_pos]] <-
                    step$lambda_accepted
                diagnostics$lambda_log_accept_ratio[[retained_pos]] <-
                    step$lambda_log_accept_ratio
                diagnostics$lambda_proposal_jump[[retained_pos]] <-
                    step$lambda_proposal_jump
                diagnostics$lambda_actual_jump[[retained_pos]] <-
                    step$lambda_actual_jump
                diagnostics$macro_q_accepted[[retained_pos]] <-
                    step$macro_q_accepted
                diagnostics$macro_q_log_accept_ratio[[retained_pos]] <-
                    step$macro_q_log_accept_ratio
                diagnostics$macro_q_eta_proposal_jump[retained_pos, ] <-
                    step$macro_q_eta_proposal_jump
                diagnostics$macro_q_eta_actual_jump[retained_pos, ] <-
                    step$macro_q_eta_actual_jump
                retained_pos <- retained_pos + 1L
            }

            elapsed <- elapsed_before_resume +
                (proc.time()[[3L]] - segment_started)
            if (iter %% progress_every == 0L || iter == n_total) {
                rate <- iter / elapsed
                eta_seconds <- if (rate > 0) (n_total - iter) / rate else NA_real_
                message(sprintf(
                    paste0(
                        "[collapsed-macro-q] %s iter %d/%d (%.1f%%) ",
                        "elapsed %.1f min rate %.3f iter/s ETA %.1f min ",
                        "lambda_accept %.3f macro_q_accept %.3f"
                    ),
                    chain_label,
                    iter,
                    n_total,
                    100 * iter / n_total,
                    elapsed / 60,
                    rate,
                    eta_seconds / 60,
                    lambda_accept_count / proposal_count,
                    macro_q_accept_count / proposal_count
                ))
                if (!is.null(log_connection)) flush(log_connection)
            }

#            if (!is.null(checkpoint_path) &&  # Update 2026-11-15: Disable periodic and final MCMC checkpoint output; keep sampling and final results unchanged.
#                (iter %% checkpoint_every == 0L || iter == n_total)) {
#                save_collapsed_macro_q_checkpoint(
#                    checkpoint_path,
#                    checkpoint_object(iter, elapsed)
#                )
#            }
        }
    }

    elapsed_total <- elapsed_before_resume +
        (proc.time()[[3L]] - segment_started)
    if (retained_pos != M + 1L || any(vapply(draws, is.null, logical(1L)))) {
        stop("Collapsed macro-Q chain did not retain the requested draws")
    }
    list(
        draws = draws,
        retained_indices = seq_len(M),
        diagnostics = diagnostics,
        config = c(expected_config, list(retained_iterations = retained_iterations)),
        timing = list(
            elapsed_seconds = elapsed_total,
            stage_seconds = stage_totals
        ),
        acceptance = list(
            lambda_all_iterations = lambda_accept_count / proposal_count,
            macro_q_all_iterations = macro_q_accept_count / proposal_count,
            lambda_retained = mean(diagnostics$lambda_accepted),
            macro_q_retained = mean(diagnostics$macro_q_accepted)
        ),
        sampler_context = sampler_context
    )
}
