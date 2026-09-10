revision_timestamp <- function(time = Sys.time()) {
    format(time, "%Y-%m-%d %H:%M:%S %Z")
}

revision_elapsed <- function(seconds) {
    seconds <- as.numeric(seconds)
    sprintf(
        "%02d:%02d:%02d",
        floor(seconds / 3600),
        floor((seconds %% 3600) / 60),
        floor(seconds %% 60)
    )
}

revision_atomic_save_rds <- function(object, path, compress = "gzip") {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    temporary <- paste0(path, ".tmp_", Sys.getpid())
    saveRDS(object, temporary, compress = compress)
    if (!file.rename(temporary, path)) {
        unlink(temporary)
        stop("Unable to atomically save ", path)
    }
    invisible(path)
}

revision_log <- function(stage, ...) {
    line <- paste0("[", revision_timestamp(), "] [", stage, "] ", paste0(...))
    message(line)
    connection <- getOption("revision_log_connection")
    if (!is.null(connection)) try(flush(connection), silent = TRUE)
    invisible(line)
}

read_revision_controls <- function(config_row, experiment) {
    read_integer <- function(name, default) {
        value <- if (name %in% names(config_row)) {
            suppressWarnings(as.integer(config_row[[name]][[1L]]))
        } else {
            as.integer(default)
        }
        if (is.na(value) || value < 1L) stop(name, " must be a positive integer")
        value
    }
    read_numeric <- function(name, default) {
        value <- if (name %in% names(config_row)) {
            suppressWarnings(as.numeric(config_row[[name]][[1L]]))
        } else {
            as.numeric(default)
        }
        if (!is.finite(value)) stop(name, " must be finite")
        value
    }
    relative_scale <- c(
        CUMFNS = read_numeric("macro_q_relative_scale_CUMFNS", 1),
        FEDFUNDS = read_numeric("macro_q_relative_scale_FEDFUNDS", 0.8),
        PCEPI_PC1 = read_numeric("macro_q_relative_scale_PCEPI_PC1", 0.5)
    )
    controls <- list(
        total_cores = read_integer("no_cores", experiment$no_cores),
        chib_workers = read_integer("chib_workers", 4L),
        checkpoint_every = read_integer("checkpoint_every", 500L),
        progress_every = read_integer("progress_every", 250L),
        diagnostic_chunk_size = read_integer("diagnostic_chunk_size", 500L),
        ordinate_progress_chunk_size =
            read_integer("ordinate_progress_chunk_size", 24L),
        lambda_integration_rel_tol =
            read_numeric("lambda_integration_rel_tol", 1e-8),
        lambda_integration_subdivisions =
            read_integer("lambda_integration_subdivisions", 1000L),
        lambda_mode_scout_size =
            read_integer("lambda_mode_scout_size", 101L),
        macro_q_global_scale =
            read_numeric("macro_q_proposal_scale", 0.5),
        macro_q_relative_scale = relative_scale
    )
    if (!isTRUE(all.equal(
        controls$macro_q_global_scale, 0.5, tolerance = 1e-15
    ))) {
        stop("The verified revision requires macro_q_proposal_scale=0.5")
    }
    if (!isTRUE(all.equal(
        unname(relative_scale), c(1, 0.8, 0.5), tolerance = 1e-15
    ))) {
        stop("The verified revision requires macro-Q relative scales 1,0.8,0.5")
    }
    if (!isTRUE(all.equal(
        experiment$lambda_proposal_variance, 1e-6, tolerance = 1e-15
    ))) {
        stop("The verified revision requires lambda_proposal_variance=1e-6")
    }
    if (controls$lambda_mode_scout_size < 11L ||
        controls$lambda_mode_scout_size %% 2L == 0L) {
        stop("lambda_mode_scout_size must be an odd integer of at least 11")
    }
    controls$chib_workers <- min(
        controls$chib_workers,
        controls$total_cores,
        parallel::detectCores()
    )
    controls$candidate_workers <- max(
        1L,
        floor(controls$total_cores / controls$chib_workers)
    )
    controls
}

build_revision_run_signature <- function(experiment, controls) {
    input_paths <- c(
        data = file.path(
            experiment$project_path, "Data", experiment$data_file
        ),
        split = file.path(
            experiment$project_path, "Data", experiment$split_file
        )
    )
    init_path <- ResolvePath(
        experiment$project_path, experiment$init_dir,
        default_relative = NULL
    )
    if (!is.null(init_path) && dir.exists(init_path)) {
        init_path <- file.path(init_path, "init_package.json")
    }
    if (!is.null(init_path)) input_paths <- c(input_paths, init = init_path)
    missing_inputs <- input_paths[!file.exists(input_paths)]
    if (length(missing_inputs) > 0L) {
        stop(
            "Revision input file(s) are missing: ",
            paste(missing_inputs, collapse = ", ")
        )
    }
    list(
        version = 2L,
        algorithm = "revision2_latent_presample_state_v1",
        model_name = experiment$model_name,
        input_md5 = unname(tools::md5sum(input_paths)),
        input_names = names(input_paths),
        macro_vars = experiment$macro_vars,
        macro_labels = experiment$macro_labels,
        split_vars = experiment$split_vars,
        split_var_labels = experiment$split_var_labels,
        target_regimes = experiment$target_regimes,
        ym_start = experiment$ym_start,
        ym_end = experiment$ym_end,
        cut_points = experiment$cut_points,
        tau = experiment$tau,
        seed = experiment$seed,
        M = experiment$M,
        burnin = experiment$burnin,
        step = experiment$step,
        min_num_regime = experiment$min_num_regime,
        prior_lambda_lower = experiment$prior_lambda_lower,
        prior_lambda_upper = experiment$prior_lambda_upper,
        prior_alpha = experiment$prior_alpha,
        prior_beta = experiment$prior_beta,
        prior_m0 = experiment$prior_m0,
        prior_B0_scale = experiment$prior_B0_scale,
        prior_A_rho = experiment$prior_A_rho,
        prior_A_kappa = experiment$prior_A_kappa,
        lambda_proposal_variance = experiment$lambda_proposal_variance,
        macro_q_global_scale = controls$macro_q_global_scale,
        macro_q_relative_scale = controls$macro_q_relative_scale,
        lambda_integration_rel_tol =
            controls$lambda_integration_rel_tol,
        lambda_integration_subdivisions =
            controls$lambda_integration_subdivisions,
        lambda_mode_scout_size = controls$lambda_mode_scout_size
    )
}

build_revision_candidate_signature <- function(
    run_signature,
    candidate_row,
    current_leaf_nodes,
    candidate_leaf_nodes,
    regime
) {
    list(
        version = 2L,
        run = run_signature,
        candidate = list(
            candidate_id = as.character(candidate_row$candidate_id[[1L]]),
            candidate_index =
                as.integer(candidate_row$candidate_index[[1L]]),
            parent_node = as.integer(candidate_row$parent_node[[1L]]),
            var = as.character(candidate_row$var[[1L]]),
            cut = as.numeric(candidate_row$cut[[1L]])
        ),
        current_leaf_nodes = as.integer(current_leaf_nodes),
        candidate_leaf_nodes = as.integer(candidate_leaf_nodes),
        regime = as.integer(regime)
    )
}

register_revision_candidate_signature <- function(candidate_dir, signature) {
    signature_path <- file.path(candidate_dir, "input_signature.rds")
    if (file.exists(signature_path)) {
        saved <- readRDS(signature_path)
        if (!identical(saved, signature)) {
            stop(
                "Existing candidate files do not match the current input: ",
                candidate_dir,
                ". Use a new run_id/output_tag for the changed experiment."
            )
        }
        return(invisible(signature_path))
    }
    existing <- list.files(
        candidate_dir,
        all.files = TRUE,
        no.. = TRUE,
        recursive = FALSE
    )
    if (length(existing) > 0L) {
        stop(
            "Existing candidate files have no input signature: ",
            candidate_dir,
            ". Use a new run_id/output_tag instead of reusing this directory."
        )
    }
    revision_atomic_save_rds(signature, signature_path, compress = "gzip")
    invisible(signature_path)
}

build_revision_candidate_table <- function(data, leaf_nodes, experiment) {
    raw <- expand.grid(
        cut = experiment$cut_points,
        var = experiment$split_vars,
        parent_node = sort(unique(as.integer(leaf_nodes))),
        KEEP.OUT.ATTRS = FALSE,
        stringsAsFactors = FALSE
    )
    rows <- lapply(seq_len(nrow(raw)), function(index) {
        item <- raw[index, , drop = FALSE]
        next_leaf <- as.integer(leaf_nodes)
        parent_rows <- next_leaf == item$parent_node[[1L]]
        values <- as.numeric(data[[item$var[[1L]]]])
        next_leaf[parent_rows & values <= item$cut[[1L]]] <-
            2L * item$parent_node[[1L]]
        next_leaf[parent_rows & values > item$cut[[1L]]] <-
            2L * item$parent_node[[1L]] + 1L
        counts <- table(next_leaf)
        if (length(counts) != length(unique(leaf_nodes)) + 1L ||
            any(as.integer(counts) < experiment$min_num_regime)) {
            return(NULL)
        }
        data.frame(
            parent_node = as.integer(item$parent_node[[1L]]),
            var = as.character(item$var[[1L]]),
            cut = as.numeric(item$cut[[1L]]),
            left_count = sum(next_leaf == 2L * item$parent_node[[1L]]),
            right_count = sum(next_leaf == 2L * item$parent_node[[1L]] + 1L),
            leaf_counts = paste(as.integer(counts), collapse = ";"),
            stringsAsFactors = FALSE
        )
    })
    rows <- Filter(Negate(is.null), rows)
    if (length(rows) == 0L) return(data.frame())
    result <- do.call(rbind, rows)
    rownames(result) <- NULL
    result$candidate_index <- seq_len(nrow(result))
    result$candidate_id <- sprintf("candidate_%02d", result$candidate_index)
    result[, c(
        "candidate_id", "candidate_index", "parent_node", "var", "cut",
        "left_count", "right_count", "leaf_counts"
    )]
}

apply_revision_candidate <- function(data, leaf_nodes, candidate_row) {
    next_leaf <- as.integer(leaf_nodes)
    parent <- as.integer(candidate_row$parent_node[[1L]])
    values <- as.numeric(data[[as.character(candidate_row$var[[1L]])]])
    parent_rows <- next_leaf == parent
    next_leaf[parent_rows & values <= candidate_row$cut[[1L]]] <- 2L * parent
    next_leaf[parent_rows & values > candidate_row$cut[[1L]]] <- 2L * parent + 1L
    next_leaf
}

build_revision_regime <- function(leaf_nodes) {
    mapping <- BuildRegimeMapping(sort(unique(as.integer(leaf_nodes))))
    matched <- match(as.integer(leaf_nodes), mapping$leaf_node)
    if (anyNA(matched)) stop("Unable to map every leaf node to a regime")
    as.integer(mapping$regime[matched])
}

build_revision_tree <- function(selected_splits, final_leaf_nodes) {
    tree <- list()
    if (nrow(selected_splits) > 0L) {
        for (index in seq_len(nrow(selected_splits))) {
            row <- selected_splits[index, , drop = FALSE]
            tree[[as.character(row$parent_node[[1L]])]] <- list(
                node = as.integer(row$parent_node[[1L]]),
                splitvar = as.character(row$var[[1L]]),
                splitvar_order = as.integer(row$splitvar_order[[1L]]),
                splitcut = as.numeric(row$cut[[1L]]),
                splitorder = as.integer(row$split_order[[1L]]),
                if_leaf = FALSE
            )
        }
    }
    for (leaf in sort(unique(as.integer(final_leaf_nodes)))) {
        tree[[as.character(leaf)]] <- list(
            node = leaf,
            splitvar = " ",
            splitvar_order = " ",
            splitcut = " ",
            splitorder = " ",
            if_leaf = TRUE,
            observation = sum(final_leaf_nodes == leaf)
        )
    }
    tree
}

select_revision_theta <- function(sampler_result, regime, T, y,
                                  sampler_context, seed) {
    selection <- SelectChibThetaStar(
        sampler_result = sampler_result,
        regime = regime,
        T = T,
        y = y,
        sampler_context = sampler_context
    )
    selected_index <- which.max(selection$log_kernel_draws)
    selection$source_seed <- as.integer(seed)
    selection$source_draw <- as.integer(selected_index)
    selection$pooled_index <- as.integer(selected_index)
    selection$pooled_draws <- length(get_retained_draws(sampler_result))
    selection
}

run_revision_chib <- function(full_result, theta_selection, regime, T, y,
                              sampler_context, seed, controls, run_dir,
                              lambda_proposal_variance) {
    final_path <- file.path(run_dir, "marglik_result.rds")
    if (file.exists(final_path)) {
        saved <- readRDS(final_path)
        if (isTRUE(saved$complete)) {
            revision_log("chib", "loading completed result from ", final_path)
            return(saved)
        }
    }
    theta_star <- theta_selection$theta_star
    initial_draw <- theta_selection$draw_star
    full_draws <- get_retained_draws(full_result)
    q_specification <- build_split_q_specification(
        as.character(require_global("name_yields"))
    )
    proposal_sd <- controls$macro_q_global_scale *
        unname(controls$macro_q_relative_scale)
    workers <- controls$chib_workers

    q_yields <- evaluate_q_yield_ordinate(
        full_draws = full_draws,
        theta_star = theta_star,
        yield_indices = q_specification$yield_indices,
        regime = regime,
        y = y,
        sampler_context = sampler_context,
        result_path = file.path(run_dir, "Q_yields_ordinate.rds"),
        diagnostic_chunk_size = controls$diagnostic_chunk_size,
        progress_every = controls$progress_every
    )

    macro_seeds <- seed + c(1401L, 1501L, 1601L)
    names(macro_seeds) <- q_specification$macro_names
    run_macro <- function(index) {
        spec <- q_specification$macro_specs[[index]]
        chain <- run_tuned_split_q_reduced_chain(
            spec = spec,
            theta_star = theta_star,
            initial_draw = initial_draw,
            macro_indices = q_specification$macro_indices,
            macro_proposal_sd = proposal_sd,
            M = full_result$config$M,
            burnin = full_result$config$burnin,
            mcmc_step = full_result$config$mcmc_step,
            regime = regime,
            T = T,
            y = y,
            lambda_proposal_variance = lambda_proposal_variance,
            rng_seed = macro_seeds[[spec$observed_name]],
            sampler_context = sampler_context,
            result_path = file.path(
                run_dir, paste0(spec$block, "_reduced_chain.rds")
            ),
            checkpoint_every = controls$checkpoint_every,
            progress_every = controls$progress_every
        )
        ordinate <- make_ordinate_result(
            chain, controls$diagnostic_chunk_size
        )
        split_q_atomic_save_rds(
            ordinate,
            file.path(run_dir, paste0(spec$block, "_ordinate.rds")),
            compress = "gzip"
        )
        list(chain = chain, ordinate = ordinate)
    }
    macro_results <- if (workers == 1L) {
        lapply(seq_along(q_specification$macro_specs), run_macro)
    } else {
        parallel::mclapply(
            seq_along(q_specification$macro_specs),
            run_macro,
            mc.cores = min(workers, length(q_specification$macro_specs)),
            mc.preschedule = FALSE,
            mc.set.seed = FALSE
        )
    }

    downstream_fixed <- list(
        H = c("Q"),
        mu = c("Q", "H"),
        lambda = c("Q", "H", "mu"),
        A = c("Q", "H", "mu", "lambda")
    )
    downstream_seeds <- c(
        H = seed + 2101L,
        mu = seed + 2202L,
        lambda = seed + 2303L,
        A = seed + 2404L
    )
    run_downstream <- function(block) {
        run_tuned_downstream_reduced_chain(
            block = block,
            theta_star = theta_star,
            initial_draw = initial_draw,
            fixed_blocks = downstream_fixed[[block]],
            M = full_result$config$M,
            burnin = full_result$config$burnin,
            mcmc_step = full_result$config$mcmc_step,
            regime = regime,
            T = T,
            y = y,
            lambda_proposal_variance = lambda_proposal_variance,
            rng_seed = downstream_seeds[[block]],
            sampler_context = sampler_context,
            result_path = file.path(
                run_dir, paste0(block, "_reduced_chain.rds")
            ),
            checkpoint_every = controls$checkpoint_every,
            progress_every = controls$progress_every
        )
    }
    downstream <- if (workers == 1L) {
        lapply(names(downstream_fixed), run_downstream)
    } else {
        parallel::mclapply(
            names(downstream_fixed),
            run_downstream,
            mc.cores = min(workers, length(downstream_fixed)),
            mc.preschedule = FALSE,
            mc.set.seed = FALSE
        )
    }
    names(downstream) <- names(downstream_fixed)

    evaluate_block <- function(stage, draws, evaluator) {
        evaluate_log_ordinate_parallel(
            stage = stage,
            draws = draws,
            evaluator = evaluator,
            workers = workers,
            progress_chunk_size = controls$ordinate_progress_chunk_size,
            diagnostic_chunk_size = controls$diagnostic_chunk_size,
            result_path = file.path(run_dir, paste0(stage, "_ordinate.rds"))
        )
    }
    H_result <- evaluate_block("H", downstream$H$draws, function(index) {
        draw <- downstream$H$draws[[index]]
        sum(vapply(seq_along(theta_star$Hlist), function(k) {
            log_H_conditional_density(
                theta_star$Hlist[[k]], k, draw$F_path, draw$F_pre,
                draw$Alist,
                regime, sampler_context
            )
        }, numeric(1L)))
    })
    mu_result <- evaluate_block("mu", downstream$mu$draws, function(index) {
        log_collapsed_mu_ordinate_draw(
            theta_star, downstream$mu$draws[[index]], regime, y,
            sampler_context
        )
    })
    lambda_result <- evaluate_block(
        "lambda", downstream$lambda$draws, function(index) {
            log_complete_lambda_ordinate_draw(
                lambda_star = theta_star$lambda,
                draw = downstream$lambda$draws[[index]],
                regime = regime,
                y = y,
                relative_tolerance = controls$lambda_integration_rel_tol,
                subdivisions = controls$lambda_integration_subdivisions,
                mode_scout_size = controls$lambda_mode_scout_size,
                sampler_context = sampler_context
            )
        }
    )
    A_result <- evaluate_block("A", downstream$A$draws, function(index) {
        draw <- downstream$A$draws[[index]]
        sum(vapply(seq_along(theta_star$Alist), function(k) {
            log_A_conditional_density(
                theta_star$Alist[[k]], k, draw$F_path, draw$Hlist,
                regime, sampler_context
            )
        }, numeric(1L)))
    })

    macro_log <- vapply(
        macro_results,
        function(result) result$ordinate$summary$log_mean,
        numeric(1L)
    )
    names(macro_log) <- q_specification$macro_names
    log_lik_star <- KalmanLogLik(
        sampler_context$F0, sampler_context$P0, sampler_context$init_A,
        theta_star$Hlist, theta_star$Q, theta_star$Alist,
        theta_star$mulist, regime, def_lambda(theta_star$lambda), T, y
    )
    log_prior_star <- log_prior_theta(theta_star, sampler_context)
    split_Q <- q_yields$summary$log_mean + sum(macro_log)
    posterior <- split_Q + H_result$summary$log_mean +
        mu_result$summary$log_mean + lambda_result$summary$log_mean +
        A_result$summary$log_mean
    components <- data.frame(
        seed = seed,
        theta_source_seed = theta_selection$source_seed,
        theta_source_draw = theta_selection$source_draw,
        log_likelihood_star = log_lik_star,
        log_prior_star = log_prior_star,
        log_kernel_star = log_lik_star + log_prior_star,
        Q_yields_log_ordinate = q_yields$summary$log_mean,
        # Original hard-coded output columns retained for reference:
        # q_CUMFNS_log_ordinate = macro_log[["CUMFNS"]],
        # q_FEDFUNDS_log_ordinate = macro_log[["FEDFUNDS"]],
        # q_PCEPI_PC1_log_ordinate = macro_log[["PCEPI_PC1"]],
        q_macro_1_log_ordinate = unname(macro_log[[1L]]),
        q_macro_2_log_ordinate = unname(macro_log[[2L]]),
        q_macro_3_log_ordinate = unname(macro_log[[3L]]),
        split_Q_log_ordinate = split_Q,
        H_log_ordinate = H_result$summary$log_mean,
        mu_log_ordinate = mu_result$summary$log_mean,
        lambda_log_ordinate = lambda_result$summary$log_mean,
        A_log_ordinate = A_result$summary$log_mean,
        posterior_log_ordinate = posterior,
        log_marginal_likelihood = log_lik_star + log_prior_star - posterior,
        lambda_ordinate_method =
            "complete_conditional_given_F_adaptive_quadrature",
        lambda_integration_rel_tol =
            controls$lambda_integration_rel_tol,
        lambda_integration_subdivisions =
            controls$lambda_integration_subdivisions,
        lambda_mode_scout_size = controls$lambda_mode_scout_size,
        lambda_proposal_variance = lambda_proposal_variance,
        macro_q_proposal_sd = paste(proposal_sd, collapse = ";"),
        stringsAsFactors = FALSE
    )
    macro_component_columns <- c(
        "q_macro_1_log_ordinate",
        "q_macro_2_log_ordinate",
        "q_macro_3_log_ordinate"
    )
    names(components)[
        match(macro_component_columns, names(components))
    ] <- paste0("q_", names(macro_log), "_log_ordinate")

    write.csv(
        components, file.path(run_dir, "marglik_components.csv"),
        row.names = FALSE
    )
    result <- list(
        complete = TRUE,
        method = paste0(
            "chib_split_q_tuned_collapsed_macro_q_",
            "collapsed_mu_complete_conditional_lambda_adaptive"
        ),
        components = components,
        theta_selection = theta_selection,
        q_yields = q_yields,
        macro_results = macro_results,
        H_result = H_result,
        mu_result = mu_result,
        lambda_result = lambda_result,
        A_result = A_result
    )
    revision_atomic_save_rds(result, final_path, compress = "gzip")
    result
}

run_revision_candidate <- function(candidate_row, data, current_leaf_nodes,
                                   experiment, model_spec, init_values,
                                   sampler_context, controls, layer_dir,
                                   run_signature) {
    candidate_id <- as.character(candidate_row$candidate_id[[1L]])
    candidate_dir <- file.path(layer_dir, candidate_id)
    dir.create(candidate_dir, recursive = TRUE, showWarnings = FALSE)
    leaf_nodes <- apply_revision_candidate(
        data, current_leaf_nodes, candidate_row
    )
    regime <- build_revision_regime(leaf_nodes)
    candidate_signature <- build_revision_candidate_signature(
        run_signature = run_signature,
        candidate_row = candidate_row,
        current_leaf_nodes = current_leaf_nodes,
        candidate_leaf_nodes = leaf_nodes,
        regime = regime
    )
    register_revision_candidate_signature(
        candidate_dir, candidate_signature
    )
    final_path <- file.path(candidate_dir, "candidate_result.rds")
    if (file.exists(final_path)) {
        saved <- readRDS(final_path)
        if (isTRUE(saved$complete) &&
            identical(saved$input_signature, candidate_signature)) {
            return(saved)
        }
        stop("Completed candidate result has an incompatible input signature")
    }
    log_con <- file(file.path(candidate_dir, "run.log"), open = "at")
    output_sink_base <- sink.number()
    message_sink_base <- sink.number(type = "message")
    sink(log_con)
    sink(log_con, type = "message")
    old_revision <- getOption("revision_log_connection")
    old_split <- getOption("split_q_log_connection")
    old_chib <- getOption("tuned_chib_log_connection")
    options(
        revision_log_connection = log_con,
        split_q_log_connection = log_con,
        tuned_chib_log_connection = log_con
    )
    candidate_success <- FALSE
    on.exit({
        if (!candidate_success) {
            try(writeLines(
                c(
                    paste("failed_or_interrupted", revision_timestamp()),
                    paste("candidate", candidate_id)
                ),
                file.path(candidate_dir, "STATUS_FAILED")
            ), silent = TRUE)
        }
        options(
            revision_log_connection = old_revision,
            split_q_log_connection = old_split,
            tuned_chib_log_connection = old_chib
        )
        if (sink.number(type = "message") > message_sink_base) {
            sink(type = "message")
        }
        while (sink.number() > output_sink_base) sink()
        if (isOpen(log_con)) close(log_con)
    }, add = TRUE)
    started <- Sys.time()
    revision_log(
        "candidate", "start ", candidate_id,
        "; node=", candidate_row$parent_node[[1L]],
        "; split=", candidate_row$var[[1L]], "<=", candidate_row$cut[[1L]]
    )
    y <- as.matrix(data[, model_spec$name_yields, drop = FALSE])
    storage.mode(y) <- "double"
    initial_state <- make_initial_sampler_state(
        init_values$init_A, init_values$init_H, init_values$init_mu,
        init_values$init_Q, init_values$lambda0, regime
    )
    q_spec <- macro_q_specification(model_spec$name_yields)
    full_dir <- file.path(candidate_dir, "full_mcmc")
    dir.create(full_dir, recursive = TRUE, showWarnings = FALSE)
    full_path <- file.path(full_dir, "sampler_result.rds")
    if (file.exists(full_path)) {
        full_result <- readRDS(full_path)
    } else {
        full_result <- RunCollapsedMacroQChain(
            initial_state = initial_state,
            sampler_context = sampler_context,
            M = experiment$M,
            burnin = experiment$burnin,
            mcmc_step = experiment$step,
            regime = regime,
            T = nrow(y),
            y = y,
            lambda_proposal_variance =
                experiment$lambda_proposal_variance,
            q_spec = q_spec,
            macro_q_proposal_scale = controls$macro_q_global_scale,
            macro_q_proposal_factor =
                diag(unname(controls$macro_q_relative_scale)),
            rng_seed = experiment$seed,
            checkpoint_path = file.path(full_dir, "chain_checkpoint.rds"),
            checkpoint_every = controls$checkpoint_every,
            progress_every = controls$progress_every,
            log_connection = log_con,
            chain_label = paste0(candidate_id, "_full")
        )
        revision_atomic_save_rds(
            full_result, full_path, compress = "gzip"
        )
    }
    theta_path <- file.path(candidate_dir, "theta_star.rds")
    if (file.exists(theta_path)) {
        theta_selection <- readRDS(theta_path)
    } else {
        theta_selection <- select_revision_theta(
            full_result, regime, nrow(y), y, sampler_context,
            experiment$seed
        )
        revision_atomic_save_rds(
            theta_selection, theta_path, compress = "gzip"
        )
    }
    chib_dir <- file.path(candidate_dir, "chib")
    dir.create(chib_dir, recursive = TRUE, showWarnings = FALSE)
    chib <- run_revision_chib(
        full_result, theta_selection, regime, nrow(y), y,
        sampler_context, experiment$seed, controls, chib_dir,
        experiment$lambda_proposal_variance
    )
    elapsed <- as.numeric(difftime(Sys.time(), started, units = "secs"))
    result <- list(
        complete = TRUE,
        input_signature = candidate_signature,
        candidate = candidate_row,
        leaf_nodes = leaf_nodes,
        regime = regime,
        full_result_path = full_path,
        theta_path = theta_path,
        chib_result_path = file.path(chib_dir, "marglik_result.rds"),
        log_marginal_likelihood =
            chib$components$log_marginal_likelihood[[1L]],
        elapsed_seconds = elapsed
    )
    revision_atomic_save_rds(result, final_path, compress = "gzip")
    writeLines(
        c(
            paste("completed", revision_timestamp()),
            paste("elapsed_seconds", sprintf("%.3f", elapsed))
        ),
        file.path(candidate_dir, "STATUS_COMPLETE")
    )
    if (file.exists(file.path(candidate_dir, "STATUS_FAILED"))) {
        unlink(file.path(candidate_dir, "STATUS_FAILED"))
    }
    candidate_success <- TRUE
    revision_log(
        "candidate", "complete ", candidate_id,
        "; logml=", sprintf("%.6f", result$log_marginal_likelihood),
        "; elapsed=", revision_elapsed(elapsed)
    )
    result
}

run_revision_single_regime_experiment <- function(experiment, config_row,
                                                  output_paths) {
    model_spec <- BuildModelSpec(experiment)
    init_values <- LoadInitialValues(experiment, model_spec)
    prior_spec <- BuildPriorSpec(experiment, model_spec, init_values)
    global_items <- AssignExperimentGlobals(
        experiment, model_spec, prior_spec, init_values, output_paths
    )
    data_obj <- LoadExperimentData(
        experiment, model_spec, output_paths$inputpath
    )
    data <- data_obj$yields_char
    controls <- read_revision_controls(config_row, experiment)
    run_signature <- build_revision_run_signature(experiment, controls)
    sampler_context <- BuildSamplerContext(
        F0 = init_values$F0,
        P0 = init_values$P0,
        init_A = init_values$init_A
    )
    list2env(list(
        M = experiment$M,
        burnin = experiment$burnin,
        mcmc_step = experiment$step,
        lambda_proposal_variance = experiment$lambda_proposal_variance,
        min_num_regime = experiment$min_num_regime,
        split_seed_base = experiment$seed
    ), envir = .GlobalEnv)
    list2env(global_items, envir = .GlobalEnv)

    overall_started <- Sys.time()
    current_leaf_nodes <- rep(1L, nrow(data))
    final_regime <- build_revision_regime(current_leaf_nodes)
    y <- as.matrix(data[, model_spec$name_yields, drop = FALSE])
    storage.mode(y) <- "double"
    revision_log(
        "overall", "start single-regime run_id=", experiment$run_id,
        "; observations=", nrow(data),
        "; total_cores=", controls$total_cores,
        "; chib_workers=", controls$chib_workers
    )

    root_dir <- file.path(output_paths$run_root, "root_model")
    dir.create(root_dir, recursive = TRUE, showWarnings = FALSE)
    root_signature <- list(
        version = 1L,
        model = "single_regime_root",
        run = run_signature,
        leaf_nodes = current_leaf_nodes,
        regime = final_regime
    )
    register_revision_candidate_signature(root_dir, root_signature)
    model_result_path <- file.path(root_dir, "model_result.rds")

    if (file.exists(model_result_path)) {
        model_result <- readRDS(model_result_path)
        if (!isTRUE(model_result$complete) ||
            !identical(model_result$input_signature, root_signature)) {
            stop("Completed root-model result has an incompatible input signature")
        }
        final_full <- readRDS(model_result$full_result_path)
        revision_log(
            "root", "loading completed single-regime result from ",
            model_result_path
        )
    } else {
        root_started <- Sys.time()
        initial_state <- make_initial_sampler_state(
            init_values$init_A, init_values$init_H, init_values$init_mu,
            init_values$init_Q, init_values$lambda0, final_regime
        )
        q_spec <- macro_q_specification(model_spec$name_yields)
        full_dir <- file.path(root_dir, "full_mcmc")
        dir.create(full_dir, recursive = TRUE, showWarnings = FALSE)
        full_path <- file.path(full_dir, "sampler_result.rds")
        if (file.exists(full_path)) {
            final_full <- readRDS(full_path)
        } else {
            final_full <- RunCollapsedMacroQChain(
                initial_state = initial_state,
                sampler_context = sampler_context,
                M = experiment$M,
                burnin = experiment$burnin,
                mcmc_step = experiment$step,
                regime = final_regime,
                T = nrow(y),
                y = y,
                lambda_proposal_variance =
                    experiment$lambda_proposal_variance,
                q_spec = q_spec,
                macro_q_proposal_scale = controls$macro_q_global_scale,
                macro_q_proposal_factor =
                    diag(unname(controls$macro_q_relative_scale)),
                rng_seed = experiment$seed,
                checkpoint_path = file.path(
                    full_dir, "chain_checkpoint.rds"
                ),
                checkpoint_every = controls$checkpoint_every,
                progress_every = controls$progress_every,
                log_connection = getOption("revision_log_connection"),
                chain_label = "root_model_full"
            )
            revision_atomic_save_rds(
                final_full, full_path, compress = "gzip"
            )
        }

        theta_path <- file.path(root_dir, "theta_star.rds")
        if (file.exists(theta_path)) {
            theta_selection <- readRDS(theta_path)
        } else {
            theta_selection <- select_revision_theta(
                final_full, final_regime, nrow(y), y, sampler_context,
                experiment$seed
            )
            revision_atomic_save_rds(
                theta_selection, theta_path, compress = "gzip"
            )
        }

        chib_dir <- file.path(root_dir, "chib")
        dir.create(chib_dir, recursive = TRUE, showWarnings = FALSE)
        chib <- run_revision_chib(
            final_full, theta_selection, final_regime, nrow(y), y,
            sampler_context, experiment$seed, controls, chib_dir,
            experiment$lambda_proposal_variance
        )
        root_elapsed <- as.numeric(difftime(
            Sys.time(), root_started, units = "secs"
        ))
        model_result <- list(
            complete = TRUE,
            input_signature = root_signature,
            leaf_nodes = current_leaf_nodes,
            regime = final_regime,
            full_result_path = full_path,
            theta_path = theta_path,
            chib_result_path = file.path(chib_dir, "marglik_result.rds"),
            log_marginal_likelihood =
                chib$components$log_marginal_likelihood[[1L]],
            elapsed_seconds = root_elapsed
        )
        revision_atomic_save_rds(
            model_result, model_result_path, compress = "gzip"
        )
        writeLines(
            c(
                paste("completed", revision_timestamp()),
                paste("elapsed_seconds", sprintf("%.3f", root_elapsed))
            ),
            file.path(root_dir, "STATUS_COMPLETE")
        )
        revision_log(
            "root", "single-regime model complete; logml=",
            sprintf("%.6f", model_result$log_marginal_likelihood),
            "; elapsed=", revision_elapsed(root_elapsed)
        )
    }

    selected <- data.frame(
        candidate_id = character(0),
        candidate_index = integer(0),
        parent_node = integer(0),
        var = character(0),
        cut = numeric(0),
        left_count = integer(0),
        right_count = integer(0),
        leaf_counts = character(0),
        split_order = integer(0),
        splitvar_order = integer(0),
        log_marginal_likelihood = numeric(0),
        stringsAsFactors = FALSE
    )
    write.csv(
        selected,
        file.path(output_paths$run_root, "selected_splits.csv"),
        row.names = FALSE
    )
    final_data <- data
    final_data$leafnode <- current_leaf_nodes
    final_data$regime <- final_regime
    tree <- build_revision_tree(selected, current_leaf_nodes)
    hat.paras <- final_full
    dir.create(output_paths$RData_path, recursive = TRUE, showWarnings = FALSE)
    save(
        hat.paras,
        file = file.path(output_paths$RData_path, "paras_MCMCsample.RData")
    )
    saveRDS(
        list(
            tree = tree,
            selected_splits = selected,
            final_leaf_nodes = current_leaf_nodes,
            final_regime = final_regime,
            layer_summaries = list()
        ),
        file.path(output_paths$RData_path, "tree_search_result.rds"),
        compress = "gzip"
    )
    parameter_result <- IdentiParameter(
        final_data, final_full, y, 1L, 1L
    )
    saveRDS(
        parameter_result,
        file.path(output_paths$RData_path, "parameter_result.rds"),
        compress = "gzip"
    )
    regime_output <- SaveRegimeOutputs(
        data = final_data,
        treelist = tree,
        para_list = parameter_result$para_list,
        output_dir = output_paths$RegimeOutput_path,
        file_prefix = "regime_outputs",
        digits = 4
    )
    overall_elapsed <- as.numeric(difftime(
        Sys.time(), overall_started, units = "secs"
    ))
    timing <- data.frame(
        run_id = experiment$run_id,
        start_time = revision_timestamp(overall_started),
        end_time = revision_timestamp(),
        elapsed_seconds = overall_elapsed,
        stringsAsFactors = FALSE
    )
    write.csv(
        timing, file.path(output_paths$run_root, "run_timing.csv"),
        row.names = FALSE
    )
    revision_log(
        "overall", "single-regime experiment complete run_id=",
        experiment$run_id,
        "; logml=", sprintf("%.6f", model_result$log_marginal_likelihood),
        "; elapsed=", revision_elapsed(overall_elapsed)
    )
    list(
        experiment = experiment,
        selected_splits = selected,
        tree = tree,
        parameter_result = parameter_result,
        regime_output = regime_output,
        log_marginal_likelihood = model_result$log_marginal_likelihood,
        elapsed_seconds = overall_elapsed
    )
}

run_revision_tree_experiment <- function(experiment, config_row,
                                         output_paths) {
    if (identical(as.integer(experiment$target_regimes), 1L)) {
        return(run_revision_single_regime_experiment(
            experiment = experiment,
            config_row = config_row,
            output_paths = output_paths
        ))
    }

    model_spec <- BuildModelSpec(experiment)
    init_values <- LoadInitialValues(experiment, model_spec)
    prior_spec <- BuildPriorSpec(experiment, model_spec, init_values)
    global_items <- AssignExperimentGlobals(
        experiment, model_spec, prior_spec, init_values, output_paths
    )
    data_obj <- LoadExperimentData(
        experiment, model_spec, output_paths$inputpath
    )
    data <- data_obj$yields_char
    controls <- read_revision_controls(config_row, experiment)
    run_signature <- build_revision_run_signature(experiment, controls)
    sampler_context <- BuildSamplerContext(
        F0 = init_values$F0,
        P0 = init_values$P0,
        init_A = init_values$init_A
    )
    list2env(list(
        M = experiment$M,
        burnin = experiment$burnin,
        mcmc_step = experiment$step,
        lambda_proposal_variance = experiment$lambda_proposal_variance,
        min_num_regime = experiment$min_num_regime,
        split_seed_base = experiment$seed
    ), envir = .GlobalEnv)
    list2env(global_items, envir = .GlobalEnv)

    overall_started <- Sys.time()
    revision_log(
        "overall", "start run_id=", experiment$run_id,
        "; observations=", nrow(data),
        "; target_regimes=", experiment$target_regimes,
        "; total_cores=", controls$total_cores,
        "; chib_workers_per_candidate=", controls$chib_workers,
        "; maximum_candidate_workers=", controls$candidate_workers
    )
    current_leaf_nodes <- rep(1L, nrow(data))
    selected_rows <- list()
    all_layer_summaries <- list()
    selected_full_path <- NULL
    for (split_order in seq_len(experiment$target_regimes - 1L)) {
        layer_started <- Sys.time()
        candidates <- build_revision_candidate_table(
            data, current_leaf_nodes, experiment
        )
        if (nrow(candidates) == 0L) {
            stop("No legal candidates at split order ", split_order)
        }
        layer_dir <- file.path(
            output_paths$run_root,
            "candidates",
            sprintf("split_%02d", split_order)
        )
        dir.create(layer_dir, recursive = TRUE, showWarnings = FALSE)
        write.csv(
            candidates, file.path(layer_dir, "candidate_map.csv"),
            row.names = FALSE
        )
        candidate_workers <- min(
            nrow(candidates), controls$candidate_workers
        )
        revision_log(
            "split", "order=", split_order,
            "; legal_candidates=", nrow(candidates),
            "; candidate_workers=", candidate_workers,
            "; bounded_total_workers<=",
            candidate_workers * controls$chib_workers
        )
        run_one <- function(index) {
            run_revision_candidate(
                candidates[index, , drop = FALSE],
                data, current_leaf_nodes, experiment, model_spec,
                init_values, sampler_context, controls, layer_dir,
                run_signature
            )
        }
        results <- if (candidate_workers == 1L) {
            lapply(seq_len(nrow(candidates)), run_one)
        } else {
            parallel::mclapply(
                seq_len(nrow(candidates)),
                run_one,
                mc.cores = candidate_workers,
                mc.preschedule = FALSE,
                mc.set.seed = FALSE
            )
        }
        valid <- vapply(
            results,
            function(result) is.list(result) && isTRUE(result$complete) &&
                is.finite(result$log_marginal_likelihood),
            logical(1L)
        )
        if (!all(valid)) {
            failed_indices <- which(!valid)
            failed_messages <- vapply(failed_indices, function(index) {
                result <- results[[index]]
                detail <- if (inherits(result, "try-error")) {
                    trimws(as.character(result))
                } else if (is.list(result) && !is.null(result$error)) {
                    as.character(result$error)
                } else {
                    "invalid or incomplete candidate result"
                }
                paste0(candidates$candidate_id[[index]], ": ", detail)
            }, character(1L))
            stop(
                "Candidate failure(s) at split order ", split_order, ": ",
                paste(failed_messages, collapse = "; ")
            )
        }
        logml <- vapply(
            results, function(result) result$log_marginal_likelihood,
            numeric(1L)
        )
        summary <- candidates
        summary$log_marginal_likelihood <- logml
        summary$rank <- rank(-logml, ties.method = "first")
        summary$elapsed_seconds <- vapply(
            results, function(result) result$elapsed_seconds, numeric(1L)
        )
        summary <- summary[order(summary$rank), , drop = FALSE]
        write.csv(
            summary, file.path(layer_dir, "candidate_rankings.csv"),
            row.names = FALSE
        )
        winner_index <- which.max(logml)
        winner <- candidates[winner_index, , drop = FALSE]
        winner$split_order <- split_order
        winner$splitvar_order <- match(
            winner$var[[1L]], experiment$split_vars
        )
        winner$log_marginal_likelihood <- logml[[winner_index]]
        selected_rows[[split_order]] <- winner
        current_leaf_nodes <- results[[winner_index]]$leaf_nodes
        selected_full_path <- results[[winner_index]]$full_result_path
        all_layer_summaries[[split_order]] <- summary
        layer_elapsed <- as.numeric(difftime(
            Sys.time(), layer_started, units = "secs"
        ))
        revision_log(
            "split", "order=", split_order,
            " complete; winner=", winner$candidate_id[[1L]],
            "; node=", winner$parent_node[[1L]],
            "; split=", winner$var[[1L]], "<=", winner$cut[[1L]],
            "; logml=", sprintf("%.6f", logml[[winner_index]]),
            "; elapsed=", revision_elapsed(layer_elapsed)
        )
    }

    selected <- do.call(rbind, selected_rows)
    rownames(selected) <- NULL
    write.csv(
        selected,
        file.path(output_paths$run_root, "selected_splits.csv"),
        row.names = FALSE
    )
    final_regime <- build_revision_regime(current_leaf_nodes)
    final_data <- data
    final_data$leafnode <- current_leaf_nodes
    final_data$regime <- final_regime
    tree <- build_revision_tree(selected, current_leaf_nodes)
    final_full <- readRDS(selected_full_path)
    hat.paras <- final_full
    dir.create(output_paths$RData_path, recursive = TRUE, showWarnings = FALSE)
    save(
        hat.paras,
        file = file.path(output_paths$RData_path, "paras_MCMCsample.RData")
    )
    saveRDS(
        list(
            tree = tree,
            selected_splits = selected,
            final_leaf_nodes = current_leaf_nodes,
            final_regime = final_regime,
            layer_summaries = all_layer_summaries
        ),
        file.path(output_paths$RData_path, "tree_search_result.rds"),
        compress = "gzip"
    )
    y <- as.matrix(final_data[, model_spec$name_yields, drop = FALSE])
    storage.mode(y) <- "double"
    parameter_result <- IdentiParameter(
        final_data, final_full, y, 1L, 1L
    )
    saveRDS(
        parameter_result,
        file.path(output_paths$RData_path, "parameter_result.rds"),
        compress = "gzip"
    )
    regime_output <- SaveRegimeOutputs(
        data = final_data,
        treelist = tree,
        para_list = parameter_result$para_list,
        output_dir = output_paths$RegimeOutput_path,
        file_prefix = "regime_outputs",
        digits = 4
    )
    overall_elapsed <- as.numeric(difftime(
        Sys.time(), overall_started, units = "secs"
    ))
    timing <- data.frame(
        run_id = experiment$run_id,
        start_time = revision_timestamp(overall_started),
        end_time = revision_timestamp(),
        elapsed_seconds = overall_elapsed,
        stringsAsFactors = FALSE
    )
    write.csv(
        timing, file.path(output_paths$run_root, "run_timing.csv"),
        row.names = FALSE
    )
    revision_log(
        "overall", "tree experiment complete run_id=", experiment$run_id,
        "; elapsed=", revision_elapsed(overall_elapsed)
    )
    list(
        experiment = experiment,
        selected_splits = selected,
        tree = tree,
        parameter_result = parameter_result,
        regime_output = regime_output,
        elapsed_seconds = overall_elapsed
    )
}
