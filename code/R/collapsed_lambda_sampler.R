stack_mu_list <- function(mulist) {
    as.numeric(unlist(mulist, use.names = FALSE))
}

draw_collapsed_mu_from_params <- function(params) {
    noise <- as.numeric(backsolve(
        params$chol_precision,
        stats::rnorm(params$G * params$d)
    ))
    mu_vector <- params$mean + noise
    list(
        mu_vector = mu_vector,
        mulist = mu_vector_to_list(mu_vector, params$d, params$G)
    )
}

# Evaluate the Kalman likelihood quadratic at a sampled mu. This is exactly
# log p(y | mu, lambda, A, H, Q), with F_{1:T} integrated out.
collapsed_mu_loglik_at_draw <- function(mu_vector, params) {
    quadratic <- sum(mu_vector * as.numeric(
        params$likelihood_precision %*% mu_vector
    ))
    linear <- sum(mu_vector * params$likelihood_linear)
    as.numeric(params$loglik_at_zero - 0.5 * quadratic + linear)
}

log_collapsed_lambda_target <- function(lambda_value, Hlist, Q, Alist,
                                        mulist, regime, T, y,
                                        sampler_context) {
    if (!is.finite(lambda_value) ||
        lambda_value < sampler_context$lower_unif ||
        lambda_value > sampler_context$upper_unif) {
        return(-Inf)
    }

    KalmanLogLik(
        sampler_context$F0,
        sampler_context$P0,
        sampler_context$init_A,
        Hlist,
        Q,
        Alist,
        mulist,
        regime,
        def_lambda(lambda_value),
        T,
        y
    )
}

sample_lambda_collapsed_kalman <- function(lambda_current,
                                            current_log_target,
                                            Hlist, Q, Alist, mulist,
                                            regime, T, y,
                                            proposal_variance,
                                            sampler_context) {
    if (!is.finite(current_log_target)) {
        stop("Current collapsed-lambda log target must be finite")
    }
    if (!is.finite(proposal_variance) || proposal_variance <= 0) {
        stop("Collapsed-lambda proposal variance must be positive")
    }
    lambda_proposed <- stats::rnorm(
        1L,
        mean = lambda_current,
        sd = sqrt(proposal_variance)
    )

    proposed_log_target <- log_collapsed_lambda_target(
        lambda_value = lambda_proposed,
        Hlist = Hlist,
        Q = Q,
        Alist = Alist,
        mulist = mulist,
        regime = regime,
        T = T,
        y = y,
        sampler_context = sampler_context
    )
    log_accept_ratio <- proposed_log_target - current_log_target
    accepted <- is.finite(log_accept_ratio) &&
        log(stats::runif(1L)) < min(0, log_accept_ratio)

    list(
        lambda = if (accepted) lambda_proposed else lambda_current,
        log_target = if (accepted) proposed_log_target else current_log_target,
        accepted = accepted,
        log_accept_ratio = as.numeric(log_accept_ratio),
        proposal = as.numeric(lambda_proposed),
        proposal_jump = as.numeric(lambda_proposed - lambda_current),
        actual_jump = if (accepted) {
            as.numeric(lambda_proposed - lambda_current)
        } else {
            0
        }
    )
}

one_gibbs_step_collapsed_mu_lambda <- function(state, sampler_context,
                                                regime, T, y,
                                                lambda_proposal_variance) {
    stage_started <- proc.time()[[3L]]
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
    mu_seconds <- proc.time()[[3L]] - stage_started

    stage_started <- proc.time()[[3L]]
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
    lambda_seconds <- proc.time()[[3L]] - stage_started

    stage_started <- proc.time()[[3L]]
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
    ffbs_seconds <- proc.time()[[3L]] - stage_started

    stage_started <- proc.time()[[3L]]
    state$Q <- sample_Q_given_F_mu_lambda(
        state$F_path,
        state$mulist,
        state$lambda,
        regime,
        y,
        sampler_context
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
    parameter_seconds <- proc.time()[[3L]] - stage_started

    list(
        state = state,
        forward_filter_loglik = as.numeric(listpost$forward_filter_loglik),
        lambda_accepted = lambda_draw$accepted,
        lambda_log_accept_ratio = lambda_draw$log_accept_ratio,
        lambda_proposal = lambda_draw$proposal,
        lambda_proposal_jump = lambda_draw$proposal_jump,
        lambda_actual_jump = lambda_draw$actual_jump,
        stage_seconds = c(
            collapsed_mu = mu_seconds,
            collapsed_lambda = lambda_seconds,
            ffbs = ffbs_seconds,
            parameter_blocks = parameter_seconds
        )
    )
}

save_chain_checkpoint <- function(path, checkpoint) {
    if (is.null(path)) return(invisible(NULL))
    temporary_path <- paste0(path, ".next")
    saveRDS(checkpoint, temporary_path, compress = FALSE)
    if (!file.rename(temporary_path, path)) {
        stop("Unable to atomically replace checkpoint: ", path)
    }
    invisible(NULL)
}

RunCollapsedMuLambdaChain <- function(initial_state, sampler_context,
                                      M, burnin, mcmc_step,
                                      regime, T, y,
                                      lambda_proposal_variance,
                                      rng_seed,
                                      checkpoint_path = NULL,
                                      checkpoint_every = 500L,
                                      progress_every = 500L,
                                      log_connection = NULL,
                                      chain_label = "collapsed_mu_lambda_full") {
    M <- as.integer(M)
    burnin <- as.integer(burnin)
    mcmc_step <- as.integer(mcmc_step)
    checkpoint_every <- as.integer(checkpoint_every)
    progress_every <- as.integer(progress_every)
    n_total <- burnin + mcmc_step * M
    if (M < 1L || burnin < 0L || mcmc_step < 1L) {
        stop("M and mcmc_step must be positive; burnin must be non-negative")
    }
    if (checkpoint_every < 1L || progress_every < 1L) {
        stop("Checkpoint and progress intervals must be positive")
    }
    if (!is.finite(rng_seed)) stop("A finite RNG seed is required")
    retained_iterations <- make_retained_indices(M, burnin, mcmc_step)

    expected_config <- list(
        version = 2L,
        algorithm = "latent_presample_state_v1",
        M = M,
        burnin = burnin,
        mcmc_step = mcmc_step,
        n_total = n_total,
        lambda_proposal_variance = as.numeric(lambda_proposal_variance),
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
        total_accept_count <- checkpoint$total_accept_count
        total_proposal_count <- checkpoint$total_proposal_count
        assign(".Random.seed", checkpoint$rng_state, envir = .GlobalEnv)
        message(
            "[collapsed-mu-lambda] resume ", chain_label,
            " from iter ", checkpoint$iter, "/", n_total
        )
        if (!is.null(log_connection)) flush(log_connection)
    } else {
        set.seed(as.integer(rng_seed))
        state <- initial_state
        draws <- vector("list", M)
        diagnostics <- list(
            forward_filter_loglik = rep(NA_real_, M),
            lambda_accepted = rep(NA, M),
            lambda_log_accept_ratio = rep(NA_real_, M),
            lambda_proposal = rep(NA_real_, M),
            lambda_proposal_jump = rep(NA_real_, M),
            lambda_actual_jump = rep(NA_real_, M)
        )
        retained_pos <- 1L
        start_iter <- 1L
        elapsed_before_resume <- 0
        stage_totals <- c(
            collapsed_mu = 0,
            collapsed_lambda = 0,
            ffbs = 0,
            parameter_blocks = 0
        )
        total_accept_count <- 0L
        total_proposal_count <- 0L
    }

    segment_started <- proc.time()[[3L]]
    message(
        "[collapsed-mu-lambda] start ", chain_label,
        ": total=", n_total,
        ", burnin=", burnin,
        ", step=", mcmc_step,
        ", retained=", M,
        ", proposal_variance=", format(lambda_proposal_variance, scientific = TRUE)
    )
    if (!is.null(log_connection)) flush(log_connection)

#    if (start_iter == 1L && !is.null(checkpoint_path) &&  # Update 2026-11-15: Disable initial simulation MCMC checkpoint output; keep sampling and final results unchanged.
#        !file.exists(checkpoint_path)) {
#        save_chain_checkpoint(
#            checkpoint_path,
#            list(
#                config = expected_config,
#                iter = 0L,
#                state = state,
#                draws = draws,
#                diagnostics = diagnostics,
#                retained_pos = retained_pos,
#                elapsed_seconds = elapsed_before_resume,
#                stage_totals = stage_totals,
#                total_accept_count = total_accept_count,
#                total_proposal_count = total_proposal_count,
#                rng_state = get(".Random.seed", envir = .GlobalEnv)
#            )
#        )
#    }

    if (start_iter <= n_total) {
        for (iter in seq.int(start_iter, n_total)) {
            step_result <- one_gibbs_step_collapsed_mu_lambda(
                state = state,
                sampler_context = sampler_context,
                regime = regime,
                T = T,
                y = y,
                lambda_proposal_variance = lambda_proposal_variance
            )
            state <- step_result$state
            stage_totals <- stage_totals + step_result$stage_seconds
            total_proposal_count <- total_proposal_count + 1L
            total_accept_count <- total_accept_count +
                as.integer(step_result$lambda_accepted)

            if (retained_pos <= M &&
                iter == retained_iterations[[retained_pos]]) {
                draws[[retained_pos]] <- state_to_draw(state)
                diagnostics$forward_filter_loglik[[retained_pos]] <-
                    step_result$forward_filter_loglik
                diagnostics$lambda_accepted[[retained_pos]] <-
                    step_result$lambda_accepted
                diagnostics$lambda_log_accept_ratio[[retained_pos]] <-
                    step_result$lambda_log_accept_ratio
                diagnostics$lambda_proposal[[retained_pos]] <-
                    step_result$lambda_proposal
                diagnostics$lambda_proposal_jump[[retained_pos]] <-
                    step_result$lambda_proposal_jump
                diagnostics$lambda_actual_jump[[retained_pos]] <-
                    step_result$lambda_actual_jump
                retained_pos <- retained_pos + 1L
            }

            elapsed <- elapsed_before_resume +
                (proc.time()[[3L]] - segment_started)
            if (iter %% progress_every == 0L || iter == n_total) {
                rate <- iter / elapsed
                eta <- if (rate > 0) (n_total - iter) / rate else NA_real_
                message(sprintf(
                    paste0(
                        "[collapsed-mu-lambda] %s iter %d/%d (%.1f%%) ",
                        "elapsed %.1f min rate %.3f iter/s ETA %.1f min acceptance %.3f"
                    ),
                    chain_label,
                    iter,
                    n_total,
                    100 * iter / n_total,
                    elapsed / 60,
                    rate,
                    eta / 60,
                    total_accept_count / total_proposal_count
                ))
                flush.console()
                if (!is.null(log_connection)) flush(log_connection)
            }

#            if (!is.null(checkpoint_path) &&  # Update 2026-11-15: Disable periodic and final simulation MCMC checkpoint output; keep sampling and final results unchanged.
#                (iter %% checkpoint_every == 0L || iter == n_total)) {
#                save_chain_checkpoint(
#                    checkpoint_path,
#                    list(
#                        config = expected_config,
#                        iter = iter,
#                        state = state,
#                        draws = draws,
#                        diagnostics = diagnostics,
#                        retained_pos = retained_pos,
#                        elapsed_seconds = elapsed,
#                        stage_totals = stage_totals,
#                        total_accept_count = total_accept_count,
#                        total_proposal_count = total_proposal_count,
#                        rng_state = get(".Random.seed", envir = .GlobalEnv)
#                    )
#                )
#            }
        }
    }

    if (retained_pos != M + 1L || any(vapply(draws, is.null, logical(1)))) {
        stop("Collapsed-mu-lambda chain did not retain the requested draws")
    }

    elapsed_total <- elapsed_before_resume +
        (proc.time()[[3L]] - segment_started)

    list(
        draws = draws,
        retained_indices = seq_len(M),
        diagnostics = diagnostics,
        config = c(
            expected_config,
            list(
                retained_iterations = retained_iterations,
                update_scheme = "collapsed_mu_then_collapsed_lambda_then_ffbs"
            )
        ),
        timing = list(
            elapsed_seconds = as.numeric(elapsed_total),
            stage_seconds = stage_totals
        ),
        acceptance = list(
            all_iterations = total_accept_count / total_proposal_count,
            retained_iterations = mean(
                as.numeric(diagnostics$lambda_accepted),
                na.rm = TRUE
            )
        ),
        sampler_context = sampler_context
    )
}
