load_yields_only_inputs <- function(config) {
    config <- as.list(config[1, ])
    config$tau <- as.numeric(strsplit(config$tau_months, ";", fixed = TRUE)[[1]])
    config$split_vars <- strsplit(config$split_vars, ";", fixed = TRUE)[[1]]
    config$split_var_labels <- strsplit(config$split_var_labels, ";", fixed = TRUE)[[1]]
    config$cut_points <- as.numeric(strsplit(config$cut_points, ";", fixed = TRUE)[[1]])
    config$seed <- as.integer(config$mcmc_seed)

    yields <- read.csv(file.path(config$project_path, config$simulated_yields_file), check.names = FALSE)
    yield_names <- paste0(config$tau, "m")
    names(yields)[-1] <- yield_names

    split_data <- read.csv(file.path(config$project_path, config$split_file), check.names = FALSE)
    data <- cbind(yields, split_data[, config$split_vars, drop = FALSE])
    y <- as.matrix(data[, yield_names, drop = FALSE])
    storage.mode(y) <- "double"

    model_spec <- list(
        tau = config$tau,
        len_tau = length(config$tau),
        n_yield_factors = 3L,
        n_macro = 0L,
        d = 3L,
        p = 9L,
        N = length(config$tau),
        macro_vars = character(0),
        macro_factor_names = character(0),
        macro_template_keys = character(0),
        yield_factor_names = c("Level", "Slope", "Curvature"),
        state_factor_names = c("Level", "Slope", "Curvature"),
        name_yields = yield_names,
        split_var_label_map = setNames(config$split_var_labels, config$split_vars)
    )

    init_values <- ReadInitPackageJson(file.path(config$project_path, config$prior_initialization_file))

    list(config = config, data = data, y = y, model_spec = model_spec, init_values = init_values)
}

setup_yields_only_sampler <- function(inputs) {
    config <- inputs$config
    model_spec <- inputs$model_spec
    init_values <- inputs$init_values
    prior_spec <- BuildPriorSpec(config, model_spec, init_values)

    global_items <- c(
        model_spec[c("tau", "len_tau", "n_yield_factors", "d", "p", "N")],
        prior_spec[c(
            "lower_unif", "upper_unif", "m0", "M0", "alpha", "beta",
            "mu0_pr", "B0_pr", "invB0_pr", "rho", "kappa_A", "s_hat2",
            "M_A", "m_A", "V_A", "invV_A"
        )]
    )
    list2env(global_items, envir = .GlobalEnv)

    sampler_context <- BuildSamplerContext(init_values$F0, init_values$P0, init_values$init_A)
    list(prior_spec = prior_spec, sampler_context = sampler_context)
}

run_yields_only_chib <- function(full_result, theta_selection, regime, inputs,
                                 sampler_context, run_dir) {
    dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)
    final_path <- file.path(run_dir, "marglik_result.rds")
    if (file.exists(final_path)) {
        result <- readRDS(final_path)
        if (isTRUE(result$complete)) return(result)
    }

    started <- Sys.time()
    config <- inputs$config
    y <- inputs$y
    T <- nrow(y)
    theta_star <- theta_selection$theta_star
    initial_draw <- theta_selection$draw_star
    full_draws <- get_retained_draws(full_result)
    workers <- as.integer(config$chib_workers)
    revision_log("chib", "yields-only Chib start; workers=", workers)

    q_result <- evaluate_q_yield_ordinate(
        full_draws = full_draws, theta_star = theta_star,
        yield_indices = seq_len(ncol(y)), regime = regime, y = y,
        sampler_context = sampler_context,
        result_path = file.path(run_dir, "Q_ordinate.rds"),
        diagnostic_chunk_size = as.integer(config$diagnostic_chunk_size),
        progress_every = as.integer(config$progress_every)
    )

    fixed_blocks <- list(
        H = "Q",
        mu = c("Q", "H"),
        lambda = c("Q", "H", "mu"),
        A = c("Q", "H", "mu", "lambda")
    )
    reduced_seeds <- config$seed + c(H = 2101L, mu = 2202L, lambda = 2303L, A = 2404L)
    run_downstream <- function(block) {
        run_tuned_downstream_reduced_chain(
            block = block, theta_star = theta_star, initial_draw = initial_draw,
            fixed_blocks = fixed_blocks[[block]], M = full_result$config$M,
            burnin = full_result$config$burnin,
            mcmc_step = full_result$config$mcmc_step,
            regime = regime, T = T, y = y,
            lambda_proposal_variance = as.numeric(config$lambda_proposal_variance),
            rng_seed = reduced_seeds[[block]], sampler_context = sampler_context,
            result_path = file.path(run_dir, paste0(block, "_reduced_chain.rds")),
            checkpoint_every = as.integer(config$checkpoint_every),
            progress_every = as.integer(config$progress_every)
        )
    }
    downstream <- if (workers == 1L) {
        lapply(names(fixed_blocks), run_downstream)
    } else {
        parallel::mclapply(
            names(fixed_blocks), run_downstream,
            mc.cores = min(workers, length(fixed_blocks)),
            mc.preschedule = FALSE, mc.set.seed = FALSE
        )
    }
    names(downstream) <- names(fixed_blocks)

    evaluate_block <- function(stage, draws, evaluator) {
        evaluate_log_ordinate_parallel(
            stage = stage, draws = draws, evaluator = evaluator,
            workers = workers,
            progress_chunk_size = as.integer(config$ordinate_progress_chunk_size),
            diagnostic_chunk_size = as.integer(config$diagnostic_chunk_size),
            result_path = file.path(run_dir, paste0(stage, "_ordinate.rds"))
        )
    }
    H_result <- evaluate_block("H", downstream$H$draws, function(index) {
        draw <- downstream$H$draws[[index]]
        sum(vapply(seq_along(theta_star$Hlist), function(k) {
            log_H_conditional_density(
                theta_star$Hlist[[k]], k, draw$F_path, draw$F_pre,
                draw$Alist, regime, sampler_context
            )
        }, numeric(1L)))
    })
    mu_result <- evaluate_block("mu", downstream$mu$draws, function(index) {
        log_collapsed_mu_ordinate_draw(
            theta_star, downstream$mu$draws[[index]], regime, y,
            sampler_context
        )
    })
    lambda_result <- evaluate_block("lambda", downstream$lambda$draws, function(index) {
        log_complete_lambda_ordinate_draw(
            lambda_star = theta_star$lambda,
            draw = downstream$lambda$draws[[index]], regime = regime, y = y,
            relative_tolerance = as.numeric(config$lambda_integration_rel_tol),
            subdivisions = as.integer(config$lambda_integration_subdivisions),
            mode_scout_size = as.integer(config$lambda_mode_scout_size),
            sampler_context = sampler_context
        )
    })
    A_result <- evaluate_block("A", downstream$A$draws, function(index) {
        draw <- downstream$A$draws[[index]]
        sum(vapply(seq_along(theta_star$Alist), function(k) {
            log_A_conditional_density(
                theta_star$Alist[[k]], k, draw$F_path, draw$Hlist,
                regime, sampler_context
            )
        }, numeric(1L)))
    })

    log_lik_star <- KalmanLogLik(
        sampler_context$F0, sampler_context$P0, sampler_context$init_A,
        theta_star$Hlist, theta_star$Q, theta_star$Alist,
        theta_star$mulist, regime, def_lambda(theta_star$lambda), T, y
    )
    log_prior_star <- log_prior_theta(theta_star, sampler_context)
    posterior_log_ordinate <- sum(c(
        q_result$summary$log_mean, H_result$summary$log_mean,
        mu_result$summary$log_mean, lambda_result$summary$log_mean,
        A_result$summary$log_mean
    ))
    components <- data.frame(
        seed = config$seed,
        theta_source_draw = theta_selection$source_draw,
        log_likelihood_star = log_lik_star,
        log_prior_star = log_prior_star,
        log_kernel_star = log_lik_star + log_prior_star,
        Q_log_ordinate = q_result$summary$log_mean,
        H_log_ordinate = H_result$summary$log_mean,
        mu_log_ordinate = mu_result$summary$log_mean,
        lambda_log_ordinate = lambda_result$summary$log_mean,
        A_log_ordinate = A_result$summary$log_mean,
        posterior_log_ordinate = posterior_log_ordinate,
        log_marginal_likelihood = log_lik_star + log_prior_star - posterior_log_ordinate
    )
    elapsed_seconds <- as.numeric(difftime(Sys.time(), started, units = "secs"))
    result <- list(
        complete = TRUE,
        theta_star = theta_star,
        components = components,
        ordinates = list(
            Q = q_result$summary, H = H_result$summary,
            mu = mu_result$summary, lambda = lambda_result$summary,
            A = A_result$summary
        ),
        elapsed_seconds = elapsed_seconds
    )
    revision_atomic_save_rds(result, final_path, compress = "gzip")
    revision_log(
        "chib", "yields-only Chib complete; logml=",
        sprintf("%.6f", components$log_marginal_likelihood),
        "; elapsed=", revision_elapsed(elapsed_seconds)
    )
    result
}

run_yields_only_candidate <- function(candidate_row, current_leaf_nodes, inputs,
                                      sampler_context, layer_dir) {
    config <- inputs$config
    candidate_id <- as.character(candidate_row$candidate_id[[1L]])
    candidate_dir <- file.path(layer_dir, candidate_id)
    full_dir <- file.path(candidate_dir, "full_mcmc")
    chib_dir <- file.path(candidate_dir, "chib")
    dir.create(full_dir, recursive = TRUE, showWarnings = FALSE)

    leaf_nodes <- apply_revision_candidate(inputs$data, current_leaf_nodes, candidate_row)
    regime <- build_revision_regime(leaf_nodes)
    final_path <- file.path(candidate_dir, "candidate_result.rds")
    if (file.exists(final_path)) {
        result <- readRDS(final_path)
        if (isTRUE(result$complete)) return(result)
    }

    log_con <- file(file.path(candidate_dir, "run.log"), open = "at")
    output_sink_base <- sink.number()
    message_sink_base <- sink.number(type = "message")
    sink(log_con)
    sink(log_con, type = "message")
    old_options <- options(
        revision_log_connection = log_con,
        split_q_log_connection = log_con,
        tuned_chib_log_connection = log_con
    )
    on.exit({
        options(old_options)
        if (sink.number(type = "message") > message_sink_base) sink(type = "message")
        while (sink.number() > output_sink_base) sink()
        if (isOpen(log_con)) close(log_con)
    }, add = TRUE)

    started <- Sys.time()
    revision_log(
        "candidate", "start ", candidate_id,
        "; node=", candidate_row$parent_node[[1L]],
        "; split=", candidate_row$var[[1L]], "<=", candidate_row$cut[[1L]]
    )
    initial_state <- make_initial_sampler_state(
        inputs$init_values$init_A, inputs$init_values$init_H,
        inputs$init_values$init_mu, inputs$init_values$init_Q,
        inputs$init_values$lambda0, regime
    )

    sampler_result_path <- file.path(full_dir, "sampler_result.rds")
    if (file.exists(sampler_result_path)) {
        full_result <- readRDS(sampler_result_path)
    } else {
        full_result <- RunCollapsedMuLambdaChain(
            initial_state = initial_state, sampler_context = sampler_context,
            M = as.integer(config$M), burnin = as.integer(config$burnin),
            mcmc_step = as.integer(config$step), regime = regime,
            T = nrow(inputs$y), y = inputs$y,
            lambda_proposal_variance = as.numeric(config$lambda_proposal_variance),
            rng_seed = config$seed,
            checkpoint_path = file.path(full_dir, "chain_checkpoint.rds"),
            checkpoint_every = as.integer(config$checkpoint_every),
            progress_every = as.integer(config$progress_every),
            log_connection = log_con, chain_label = paste0(candidate_id, "_full")
        )
        revision_atomic_save_rds(full_result, sampler_result_path, compress = "gzip")
    }

    theta_path <- file.path(candidate_dir, "theta_star.rds")
    if (file.exists(theta_path)) {
        theta_selection <- readRDS(theta_path)
    } else {
        theta_selection <- select_revision_theta(
            full_result, regime, nrow(inputs$y), inputs$y,
            sampler_context, config$seed
        )
        revision_atomic_save_rds(theta_selection, theta_path, compress = "gzip")
    }

    chib_result <- run_yields_only_chib(
        full_result = full_result, theta_selection = theta_selection,
        regime = regime, inputs = inputs, sampler_context = sampler_context,
        run_dir = chib_dir
    )
    elapsed_seconds <- as.numeric(difftime(Sys.time(), started, units = "secs"))
    result <- list(
        complete = TRUE,
        candidate = candidate_row,
        leaf_nodes = leaf_nodes,
        regime = regime,
        log_marginal_likelihood =
            chib_result$components$log_marginal_likelihood[[1L]],
        elapsed_seconds = elapsed_seconds
    )
    revision_atomic_save_rds(result, final_path, compress = "gzip")
    revision_log(
        "candidate", "complete ", candidate_id,
        "; logml=", sprintf("%.6f", result$log_marginal_likelihood),
        "; elapsed=", revision_elapsed(elapsed_seconds)
    )
    result
}

run_yields_only_tree_search <- function(inputs, sampler_context) {
    config <- inputs$config
    run_root <- file.path(config$project_path, config$output_subdir, config$output_tag)
    onetree_dir <- file.path(run_root, "Onetree_paraMCMCsample")
    rdata_dir <- file.path(onetree_dir, "RData")
    regime_output_dir <- file.path(onetree_dir, "RegimeOutputs")
    final_path <- file.path(rdata_dir, "tree_search_result.rds")
    if (file.exists(final_path)) {
        result <- readRDS(final_path)
        if (isTRUE(result$complete)) return(result)
    }

    started <- Sys.time()
    max_candidate_workers <- max(
        1L,
        floor(as.integer(config$no_cores) / as.integer(config$chib_workers))
    )
    revision_log(
        "overall", "yields-only tree search start; run_id=", config$run_id,
        "; observations=", nrow(inputs$data),
        "; target_regimes=", config$target_regimes,
        "; maximum_candidate_workers=", max_candidate_workers
    )

    current_leaf_nodes <- rep(1L, nrow(inputs$data))
    selected_rows <- list()
    layer_summaries <- list()
    for (split_order in seq_len(as.integer(config$target_regimes) - 1L)) {
        layer_started <- Sys.time()
        candidates <- build_revision_candidate_table(inputs$data, current_leaf_nodes, config)
        if (nrow(candidates) == 0L) stop("No legal candidates at split order ", split_order)

        layer_dir <- file.path(run_root, "candidates", sprintf("split_%02d", split_order))
        dir.create(layer_dir, recursive = TRUE, showWarnings = FALSE)
        write.csv(candidates, file.path(layer_dir, "candidate_map.csv"), row.names = FALSE)
        candidate_workers <- min(nrow(candidates), max_candidate_workers)
        revision_log(
            "split", "order=", split_order,
            "; legal_candidates=", nrow(candidates),
            "; candidate_workers=", candidate_workers,
            "; bounded_total_workers<=",
            candidate_workers * as.integer(config$chib_workers)
        )

        run_one <- function(index) {
            run_yields_only_candidate(
                candidates[index, , drop = FALSE], current_leaf_nodes,
                inputs, sampler_context, layer_dir
            )
        }
        results <- if (candidate_workers == 1L) {
            lapply(seq_len(nrow(candidates)), run_one)
        } else {
            parallel::mclapply(
                seq_len(nrow(candidates)), run_one,
                mc.cores = candidate_workers,
                mc.preschedule = FALSE, mc.set.seed = FALSE
            )
        }
        valid <- vapply(
            results,
            function(result) is.list(result) && isTRUE(result$complete) &&
                is.finite(result$log_marginal_likelihood),
            logical(1L)
        )
        if (!all(valid)) stop("One or more candidates failed at split order ", split_order)

        logml <- vapply(results, function(result) result$log_marginal_likelihood, numeric(1L))
        summary <- candidates
        summary$log_marginal_likelihood <- logml
        summary$rank <- rank(-logml, ties.method = "first")
        summary$elapsed_seconds <- vapply(
            results, function(result) result$elapsed_seconds, numeric(1L)
        )
        summary <- summary[order(summary$rank), , drop = FALSE]
        write.csv(summary, file.path(layer_dir, "candidate_rankings.csv"), row.names = FALSE)

        winner_index <- which.max(logml)
        winner <- candidates[winner_index, , drop = FALSE]
        winner$split_order <- split_order
        winner$splitvar_order <- match(winner$var[[1L]], config$split_vars)
        winner$log_marginal_likelihood <- logml[[winner_index]]
        selected_rows[[split_order]] <- winner
        current_leaf_nodes <- results[[winner_index]]$leaf_nodes
        selected_candidate_dir <- file.path(layer_dir, winner$candidate_id[[1L]])
        layer_summaries[[split_order]] <- summary
        layer_elapsed <- as.numeric(difftime(Sys.time(), layer_started, units = "secs"))
        revision_log(
            "split", "order=", split_order,
            " complete; winner=", winner$candidate_id[[1L]],
            "; node=", winner$parent_node[[1L]],
            "; split=", winner$var[[1L]], "<=", winner$cut[[1L]],
            "; logml=", sprintf("%.6f", winner$log_marginal_likelihood),
            "; elapsed=", revision_elapsed(layer_elapsed)
        )
    }

    selected_splits <- do.call(rbind, selected_rows)
    rownames(selected_splits) <- NULL
    write.csv(selected_splits, file.path(run_root, "selected_splits.csv"), row.names = FALSE)
    final_regime <- build_revision_regime(current_leaf_nodes)
    tree <- build_revision_tree(selected_splits, current_leaf_nodes)

    dir.create(rdata_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(regime_output_dir, recursive = TRUE, showWarnings = FALSE)
    final_full <- readRDS(file.path(selected_candidate_dir, "full_mcmc", "sampler_result.rds"))
    hat.paras <- final_full
    save(hat.paras, file = file.path(rdata_dir, "paras_MCMCsample.RData"))

    final_data <- inputs$data
    final_data$date <- as.Date(paste0(as.integer(final_data$date), "01"), format = "%Y%m%d")
    final_data$year <- as.integer(format(final_data$date, "%Y"))
    final_data$month <- as.integer(format(final_data$date, "%m"))
    final_data$leafnode <- current_leaf_nodes
    final_data$regime <- final_regime
    list2env(
        inputs$model_spec[c(
            "macro_factor_names", "yield_factor_names", "state_factor_names",
            "name_yields", "split_var_label_map"
        )],
        envir = .GlobalEnv
    )
    parameter_result <- IdentiParameter(final_data, final_full, inputs$y, 1L, 1L)
    saveRDS(parameter_result, file.path(rdata_dir, "parameter_result.rds"), compress = "gzip")
    SaveRegimeOutputs(
        data = final_data,
        treelist = tree,
        para_list = parameter_result$para_list,
        output_dir = regime_output_dir,
        file_prefix = "regime_outputs",
        digits = 4
    )

    ended <- Sys.time()
    elapsed_seconds <- as.numeric(difftime(ended, started, units = "secs"))
    result <- list(
        complete = TRUE,
        tree = tree,
        selected_splits = selected_splits,
        final_leaf_nodes = current_leaf_nodes,
        final_regime = final_regime,
        layer_summaries = layer_summaries,
        start_time = revision_timestamp(started),
        end_time = revision_timestamp(ended),
        elapsed_seconds = elapsed_seconds
    )
    revision_atomic_save_rds(result, final_path, compress = "gzip")
    revision_log(
        "overall", "yields-only tree search complete; elapsed=",
        revision_elapsed(elapsed_seconds)
    )
    result
}
