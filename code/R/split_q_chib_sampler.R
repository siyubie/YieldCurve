split_q_timestamp <- function(time = Sys.time()) {
    format(time, "%Y-%m-%d %H:%M:%S %Z")
}

split_q_elapsed <- function(seconds) {
    seconds <- max(0, as.numeric(seconds))
    sprintf(
        "%02d:%02d:%02d",
        floor(seconds / 3600),
        floor((seconds %% 3600) / 60),
        floor(seconds %% 60)
    )
}

split_q_load_average <- function() {
    path <- "/proc/loadavg"
    if (!file.exists(path)) {
        return(rep(NA_real_, 3L))
    }
    fields <- strsplit(readLines(path, n = 1L, warn = FALSE), " +")[[1L]]
    suppressWarnings(as.numeric(fields[seq_len(min(3L, length(fields)))]))
}

split_q_log <- function(stage, ...) {
    line <- paste0(
        "[", split_q_timestamp(), "] [", stage, "] ",
        paste0(..., collapse = "")
    )
    connection <- getOption("split_q_log_connection")
    if (is.null(connection)) {
        cat(line, "\n", sep = "")
    } else {
        cat(line, "\n", sep = "", file = connection)
        try(flush(connection), silent = TRUE)
    }
    invisible(line)
}

split_q_atomic_save_rds <- function(object, path, compress = "gzip") {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    temporary_path <- paste0(path, ".next.", Sys.getpid())
    saveRDS(object, temporary_path, compress = compress)
    if (!file.rename(temporary_path, path)) {
        unlink(temporary_path)
        stop("Unable to atomically replace: ", path)
    }
    invisible(path)
}

read_split_q_settings <- function(path) {
    settings <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
    if (nrow(settings) != 1L) {
        stop("Split-Q settings must contain exactly one row")
    }
    required <- c(
        "workers",
        "checkpoint_every",
        "progress_every",
        "diagnostic_chunk_size"
    )
    missing <- setdiff(required, names(settings))
    if (length(missing) > 0L) {
        stop("Missing split-Q setting(s): ", paste(missing, collapse = ", "))
    }
    result <- lapply(required, function(name) as.integer(settings[[name]][[1L]]))
    names(result) <- required
    if (any(!is.finite(unlist(result))) || any(unlist(result) < 1L)) {
        stop("All split-Q settings must be positive integers")
    }
    result
}

build_split_q_specification <- function(observed_names) {
    # Original hard-coded macro specification retained for reference:
    # macro_names <- c("CUMFNS", "FEDFUNDS", "PCEPI_PC1")
    # macro_indices <- match(macro_names, observed_names)
    # if (anyNA(macro_indices)) {
    #     stop(
    #         "Unable to locate all macro Q components: ",
    #         paste(macro_names[is.na(macro_indices)], collapse = ", ")
    #     )
    # }
    # yield_indices <- setdiff(seq_along(observed_names), macro_indices)
    # if (length(observed_names) != 16L || length(yield_indices) != 13L) {
    #     stop("This diagnostic requires 13 yield and 3 macro Q components")
    # }

    q_spec <- macro_q_specification(observed_names)
    macro_names <- q_spec$macro_names
    macro_indices <- q_spec$macro_indices
    yield_indices <- q_spec$yield_indices

    macro_specs <- lapply(seq_along(macro_indices), function(index) {
        fixed_indices <- c(
            yield_indices,
            if (index == 1L) integer() else macro_indices[seq_len(index - 1L)]
        )
        list(
            block = paste0("q_", macro_names[[index]]),
            observed_name = macro_names[[index]],
            target_index = as.integer(macro_indices[[index]]),
            fixed_indices = as.integer(fixed_indices),
            free_indices = as.integer(setdiff(
                seq_along(observed_names),
                fixed_indices
            ))
        )
    })

    list(
        observed_names = observed_names,
        yield_indices = as.integer(yield_indices),
        macro_indices = as.integer(macro_indices),
        macro_names = macro_names,
        macro_specs = macro_specs
    )
}

set_fixed_q_diagonal <- function(Q, q_star, fixed_indices) {
    q_diag <- diag(Q)
    if (length(q_diag) != length(q_star)) {
        stop("Q and q_star have different dimensions")
    }
    if (length(fixed_indices) > 0L) {
        q_diag[fixed_indices] <- q_star[fixed_indices]
    }
    diag(q_diag, nrow = length(q_diag), ncol = length(q_diag))
}

sample_partial_Q_given_F_mu_lambda <- function(
    F_path,
    mulist,
    lambda_value,
    regime,
    y,
    sampler_context,
    q_star,
    fixed_indices
) {
    params <- build_Q_conditional_params(
        F_path,
        mulist,
        lambda_value,
        regime,
        y,
        sampler_context
    )
    n_q <- length(params$shape)
    free_indices <- setdiff(seq_len(n_q), fixed_indices)
    q_diag <- rep(NA_real_, n_q)
    if (length(fixed_indices) > 0L) {
        q_diag[fixed_indices] <- q_star[fixed_indices]
    }
    if (length(free_indices) > 0L) {
        q_diag[free_indices] <- 1 / stats::rgamma(
            length(free_indices),
            shape = params$shape[free_indices],
            rate = params$rate[free_indices]
        )
    }
    if (any(!is.finite(q_diag)) || any(q_diag <= 0)) {
        stop("Partial-Q update produced an invalid diagonal element")
    }
    diag(q_diag, nrow = n_q, ncol = n_q)
}

one_gibbs_step_partial_q <- function(
    state,
    sampler_context,
    regime,
    T,
    y,
    lambda_proposal_variance,
    q_star,
    fixed_indices
) {
    state$Q <- set_fixed_q_diagonal(state$Q, q_star, fixed_indices)
    stage_seconds <- c(
        collapsed_mu = 0,
        collapsed_lambda = 0,
        ffbs = 0,
        partial_Q = 0,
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
    state$Q <- sample_partial_Q_given_F_mu_lambda(
        state$F_path,
        state$mulist,
        state$lambda,
        regime,
        y,
        sampler_context,
        q_star,
        fixed_indices
    )
    stage_seconds[["partial_Q"]] <- proc.time()[[3L]] - started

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
    state$Q <- set_fixed_q_diagonal(state$Q, q_star, fixed_indices)

    list(
        state = state,
        forward_filter_loglik = as.numeric(ffbs_result$forward_filter_loglik),
        lambda_accepted = isTRUE(lambda_draw$accepted),
        lambda_log_accept_ratio = as.numeric(lambda_draw$log_accept_ratio),
        stage_seconds = stage_seconds
    )
}

make_q_ordinate_record <- function(
    state,
    target_index,
    q_star,
    regime,
    y,
    sampler_context,
    forward_filter_loglik
) {
    params <- build_Q_conditional_params(
        state$F_path,
        state$mulist,
        state$lambda,
        regime,
        y,
        sampler_context
    )
    shape <- params$shape[[target_index]]
    rate <- params$rate[[target_index]]
    conditional_mean <- rate / (shape - 1)
    conditional_sd <- rate / sqrt((shape - 1)^2 * (shape - 2))
    c(
        log_density = log_inverse_gamma_density(
            q_star[[target_index]],
            shape,
            rate
        ),
        q_draw = diag(state$Q)[[target_index]],
        sse = 2 * (rate - sampler_context$beta),
        conditional_mean = conditional_mean,
        conditional_sd = conditional_sd,
        standardized_q_star =
            (q_star[[target_index]] - conditional_mean) / conditional_sd,
        lambda = state$lambda,
        forward_filter_loglik = forward_filter_loglik
    )
}

run_partial_q_reduced_chain <- function(
    spec,
    theta_star,
    initial_draw,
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
    expected_config <- list(
        version = 2L,
        algorithm = "latent_presample_state_v1",
        block = spec$block,
        observed_name = spec$observed_name,
        target_index = as.integer(spec$target_index),
        fixed_indices = as.integer(spec$fixed_indices),
        fixed_values = as.numeric(q_star[spec$fixed_indices]),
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
        accepted <- saved$accepted
        proposed <- saved$proposed
        assign(".Random.seed", saved$rng_state, envir = .GlobalEnv)
        split_q_log(
            spec$block,
            "resuming after iteration ", saved$iter, "/", n_total
        )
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
        state$Q <- set_fixed_q_diagonal(
            state$Q,
            q_star,
            spec$fixed_indices
        )
        records <- matrix(
            NA_real_,
            nrow = M,
            ncol = 8L,
            dimnames = list(NULL, c(
                "log_density",
                "q_draw",
                "sse",
                "conditional_mean",
                "conditional_sd",
                "standardized_q_star",
                "lambda",
                "forward_filter_loglik"
            ))
        )
        retained_pos <- 1L
        start_iter <- 1L
        elapsed_before <- 0
        stage_totals <- c(
            collapsed_mu = 0,
            collapsed_lambda = 0,
            ffbs = 0,
            partial_Q = 0,
            H_A = 0
        )
        accepted <- 0L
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
        ", target_index=", spec$target_index,
        ", rng_seed=", rng_seed
    )

    if (start_iter <= n_total) {
        for (iter in seq.int(start_iter, n_total)) {
            step <- one_gibbs_step_partial_q(
                state,
                sampler_context,
                regime,
                T,
                y,
                lambda_proposal_variance,
                q_star,
                spec$fixed_indices
            )
            state <- step$state
            stage_totals <- stage_totals + step$stage_seconds
            proposed <- proposed + 1L
            accepted <- accepted + as.integer(step$lambda_accepted)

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
                segment_iterations <- iter - segment_start_iter
                segment_seconds <- proc.time()[[3L]] - segment_started
                rate <- segment_iterations /
                    max(segment_seconds, .Machine$double.eps)
                eta <- (n_total - iter) / max(rate, .Machine$double.eps)
                split_q_log(
                    spec$block,
                    "iteration ", iter, "/", n_total,
                    " (", sprintf("%.1f", 100 * iter / n_total), "%)",
                    "; elapsed=", split_q_elapsed(elapsed),
                    "; rate=", sprintf("%.3f", rate), " iter/s",
                    "; ETA=", split_q_elapsed(eta),
                    "; lambda_acceptance=",
                    sprintf("%.4f", accepted / proposed)
                )
            }

            if (iter %% as.integer(checkpoint_every) == 0L ||
                iter == n_total) {
                split_q_atomic_save_rds(
                    list(
                        complete = FALSE,
                        config = expected_config,
                        iter = as.integer(iter),
                        state = state,
                        records = records,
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

    if (retained_pos != M + 1L || any(!is.finite(records))) {
        stop("Reduced chain did not retain all records for ", spec$block)
    }
    elapsed_total <- elapsed_before + proc.time()[[3L]] - segment_started
    final_q <- diag(state$Q)
    maximum_fixed_error <- if (length(spec$fixed_indices) == 0L) {
        0
    } else {
        max(abs(
            final_q[spec$fixed_indices] -
                q_star[spec$fixed_indices]
        ))
    }
    result <- list(
        complete = TRUE,
        config = expected_config,
        records = records,
        diagnostics = list(
            lambda_acceptance = accepted / proposed,
            retained_draws = M,
            maximum_final_fixed_q_error = maximum_fixed_error
        ),
        timing = list(
            elapsed_seconds = as.numeric(elapsed_total),
            stage_seconds = stage_totals
        )
    )
    split_q_atomic_save_rds(result, result_path, compress = "gzip")
    split_q_log(
        spec$block,
        "reduced chain complete; elapsed=", split_q_elapsed(elapsed_total),
        "; lambda_acceptance=",
        sprintf("%.4f", result$diagnostics$lambda_acceptance),
        "; maximum_final_fixed_q_error=",
        format(maximum_fixed_error, scientific = TRUE)
    )
    result
}

log_q_subset_ordinate_draw <- function(
    q_star,
    indices,
    draw,
    regime,
    y,
    sampler_context
) {
    params <- build_Q_conditional_params(
        draw$F_path,
        draw$mulist,
        draw$lambda,
        regime,
        y,
        sampler_context
    )
    sum(vapply(indices, function(index) {
        log_inverse_gamma_density(
            q_star[[index]],
            params$shape[[index]],
            params$rate[[index]]
        )
    }, numeric(1L)))
}

evaluate_q_yield_ordinate <- function(
    full_draws,
    theta_star,
    yield_indices,
    regime,
    y,
    sampler_context,
    result_path,
    diagnostic_chunk_size,
    progress_every = 250L
) {
    if (file.exists(result_path)) {
        result <- readRDS(result_path)
        if (!isTRUE(result$complete) ||
            length(result$values) != length(full_draws)) {
            stop("Existing yield-Q ordinate file is incomplete")
        }
        split_q_log("Q_yields", "loading completed full-chain ordinate")
        return(result)
    }
    started <- proc.time()[[3L]]
    q_star <- diag(theta_star$Q)
    values <- rep(NA_real_, length(full_draws))
    split_q_log(
        "Q_yields",
        "full-chain ordinate start: draws=", length(full_draws),
        ", components=", paste(yield_indices, collapse = ",")
    )
    for (index in seq_along(full_draws)) {
        values[[index]] <- log_q_subset_ordinate_draw(
            q_star,
            yield_indices,
            full_draws[[index]],
            regime,
            y,
            sampler_context
        )
        if (index %% as.integer(progress_every) == 0L ||
            index == length(full_draws)) {
            elapsed <- proc.time()[[3L]] - started
            rate <- index / max(elapsed, .Machine$double.eps)
            eta <- (length(full_draws) - index) /
                max(rate, .Machine$double.eps)
            split_q_log(
                "Q_yields",
                "draws ", index, "/", length(full_draws),
                " (", sprintf("%.1f", 100 * index / length(full_draws)), "%)",
                "; elapsed=", split_q_elapsed(elapsed),
                "; rate=", sprintf("%.2f", rate), " draws/s",
                "; ETA=", split_q_elapsed(eta)
            )
        }
    }
    result <- list(
        complete = TRUE,
        indices = as.integer(yield_indices),
        values = values,
        summary = summarize_log_weights(values, diagnostic_chunk_size),
        elapsed_seconds = as.numeric(proc.time()[[3L]] - started)
    )
    split_q_atomic_save_rds(result, result_path, compress = "gzip")
    split_q_log(
        "Q_yields",
        "ordinate complete; log_ordinate=",
        sprintf("%.6f", result$summary$log_mean),
        "; weight_ess=", sprintf("%.2f", result$summary$weight_ess),
        "; elapsed=", split_q_elapsed(result$elapsed_seconds)
    )
    result
}

make_ordinate_result <- function(chain_result, diagnostic_chunk_size) {
    values <- as.numeric(chain_result$records[, "log_density"])
    list(
        complete = TRUE,
        values = values,
        summary = summarize_log_weights(values, diagnostic_chunk_size),
        elapsed_seconds = 0
    )
}

safe_split_q_acf1 <- function(values) {
    variance <- stats::var(values)
    if (length(values) < 3L || !is.finite(variance) || variance == 0) {
        return(NA_real_)
    }
    as.numeric(stats::acf(
        values,
        plot = FALSE,
        lag.max = 1L
    )$acf[[2L]])
}

safe_split_q_ess <- function(values) {
    variance <- stats::var(values)
    if (length(values) < 3L || !is.finite(variance) || variance == 0) {
        return(NA_real_)
    }
    as.numeric(coda::effectiveSize(values))
}

split_q_ordinate_diagnostic_row <- function(block, summary) {
    data.frame(
        block = block,
        log_ordinate = summary$log_mean,
        weight_ess = summary$weight_ess,
        maximum_weight_share = summary$maximum_weight_share,
        maximum_draw_index = summary$maximum_index,
        chunk_log_mean_mcse = summary$chunk_log_mean_mcse,
        minimum = summary$minimum,
        median = summary$median,
        maximum = summary$maximum,
        stringsAsFactors = FALSE
    )
}

split_q_chunk_rows <- function(block, values, chunk_size) {
    chunk_ids <- ceiling(seq_along(values) / as.integer(chunk_size))
    chunks <- split(values, chunk_ids)
    do.call(rbind, lapply(seq_along(chunks), function(index) {
        summary <- summarize_log_weights(
            chunks[[index]],
            length(chunks[[index]])
        )
        data.frame(
            block = block,
            chunk = index,
            first_draw = (index - 1L) * chunk_size + 1L,
            last_draw = min(index * chunk_size, length(values)),
            log_mean = summary$log_mean,
            weight_ess = summary$weight_ess,
            maximum_weight_share = summary$maximum_weight_share,
            stringsAsFactors = FALSE
        )
    }))
}
