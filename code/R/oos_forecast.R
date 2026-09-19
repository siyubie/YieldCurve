######################## Real-time OOS forecasting ########################

# Load one annual fit and collect the objects needed for OOS prediction.
load_annual_fit <- function(config_row) {
    experiment <- NormalizeExperimentConfig(config_row)
    model_spec <- BuildModelSpec(experiment)
    output_paths <- BuildOutputPaths(experiment)

    result <- readRDS(file.path(
        output_paths$run_root,
        "experiment_result.rds"
    ))

    init_values <- LoadInitialValues(experiment, model_spec)
    data_obj <- LoadExperimentData(
        experiment,
        model_spec,
        output_paths$inputpath
    )

    para_list <- result$parameter_result$para_list
    regime_parameters <- para_list$regime_parameters
    parameters <- list(
        A = lapply(regime_parameters, `[[`, "A_mean"),
        H = lapply(regime_parameters, `[[`, "H_mean"),
        mu = lapply(regime_parameters, `[[`, "mu_mean"),
        Q = para_list$shared_parameters$Q_mean,
        Lambda = para_list$hat_Lambda
    )

    leaf_regime <- unique(data.frame(
        leafnode = para_list$ins_leafnode,
        regime = para_list$ins_regime
    ))

    list(
        experiment = experiment,
        model_spec = model_spec,
        annual_data = data_obj$yields_char,
        init_values = init_values,
        parameters = parameters,
        selected_splits = result$selected_splits,
        leaf_regime = leaf_regime,
        ins_regime = para_list$ins_regime
    )
}


# Route one OOS month through the annual fixed tree.
assign_oos_regime <- function(split_row, selected_splits, leaf_regime) {
    node <- 1L
    repeat {
        split <- selected_splits[selected_splits$parent_node == node, , drop = FALSE]
        if (nrow(split) == 0L) break
        split_value <- as.numeric(split_row[[split$var[[1L]]]])
        split_cut <- as.numeric(split$cut[[1L]])
        node <- if (split_value <= split_cut) 2L * node else 2L * node + 1L
    }

    regime <- leaf_regime$regime[match(node, leaf_regime$leafnode)]
    list(leafnode = node, regime = as.integer(regime))
}


# Predict the current state and observation before using realized yields.
kalman_predict_step <- function(state, covariance, A, H, mu, Lambda, Q) {
    a <- as.numeric(A %*% state)
    R <- symmetrize_matrix(A %*% covariance %*% t(A) + H)
    LambdaR <- Lambda %*% R
    pred_mean <- as.numeric(Lambda %*% a + Lambda %*% mu)
    pred_cov <- symmetrize_matrix(LambdaR %*% t(Lambda) + Q)

    list(a = a, R = R, LambdaR = LambdaR, pred_mean = pred_mean, pred_cov = pred_cov)
}


# Update the current state after the realized observation becomes available.
kalman_update_step <- function(prediction, observation, Lambda) {
    innovation <- as.numeric(observation - prediction$pred_mean)
    gain <- prediction$R %*% t(Lambda) %*% solve(prediction$pred_cov)
    state <- as.numeric(prediction$a + gain %*% innovation)
    covariance <- symmetrize_matrix(prediction$R - gain %*% prediction$LambdaR)

    list(state = state, covariance = covariance)
}


# Filter the annual sample to obtain the state available at the cutoff month.
filter_to_cutoff <- function(annual_fit) {
    parameters <- annual_fit$parameters
    init_values <- annual_fit$init_values
    regimes <- annual_fit$ins_regime
    observations <- as.matrix(
        annual_fit$annual_data[, annual_fit$model_spec$name_yields, drop = FALSE]
    )

    state <- init_values$F0
    covariance <- init_values$P0
    for (t in seq_len(nrow(observations))) {
        current_regime <- regimes[[t]]
        A <- if (t == 1L) init_values$init_A else parameters$A[[regimes[[t - 1L]]]]
        step <- kalman_forward_update(
            state, covariance, A, parameters$H[[current_regime]], parameters$Q,
            parameters$mu[[current_regime]], parameters$Lambda, observations[t, ]
        )
        if (!step$valid) stop("Kalman filtering failed at in-sample row ", t)
        state <- step$m
        covariance <- step$C
    }

    list(
        state = state,
        covariance = covariance,
        last_regime = as.integer(tail(regimes, 1L))
    )
}


# Forecast and update sequentially over the twelve months after one annual fit.
forecast_one_year <- function(annual_fit, monthly_information, realized_yields) {
    cutoff <- sprintf("%06d", as.integer(annual_fit$experiment$ym_end))
    forecast_year <- as.integer(substr(cutoff, 1L, 4L)) + 1L
    forecast_months <- sprintf("%04d%02d", forecast_year, 1:12)
    parameters <- annual_fit$parameters
    macro_names <- annual_fit$model_spec$macro_vars
    yield_names <- annual_fit$model_spec$name_yields[seq_len(annual_fit$model_spec$len_tau)]
    information_names <- c(
        macro_names, paste0(macro_names, "_split"),
        paste0(macro_names, "_vintage_date"),
        paste0(macro_names, "_observation_month")
    )

    cutoff_state <- filter_to_cutoff(annual_fit)
    state <- cutoff_state$state
    covariance <- cutoff_state$covariance
    previous_regime <- cutoff_state$last_regime
    forecast_rows <- vector("list", length(forecast_months))

    for (i in seq_along(forecast_months)) {
        month <- forecast_months[[i]]
        macro_row <- monthly_information[monthly_information$date == month, , drop = FALSE]
        route <- assign_oos_regime(
            macro_row, annual_fit$selected_splits, annual_fit$leaf_regime
        )
        current_regime <- route$regime
        prediction <- kalman_predict_step(
            state, covariance, parameters$A[[previous_regime]],
            parameters$H[[current_regime]], parameters$mu[[current_regime]],
            parameters$Lambda, parameters$Q
        )

        predicted_yields <- prediction$pred_mean[seq_along(yield_names)]
        prediction_values <- as.list(setNames(predicted_yields, paste0("pred_", yield_names)))
        forecast_rows[[i]] <- cbind(
            data.frame(
                training_cutoff = cutoff, date = month, leafnode = route$leafnode,
                regime = current_regime, prediction_values, check.names = FALSE
            ),
            macro_row[, information_names, drop = FALSE]
        )

        actual_yields <- as.numeric(unlist(
            realized_yields[month, yield_names, drop = FALSE], use.names = FALSE
        ))
        current_macro <- as.numeric(unlist(
            macro_row[1L, macro_names, drop = FALSE], use.names = FALSE
        ))
        update <- kalman_update_step(
            prediction, c(actual_yields, current_macro), parameters$Lambda
        )
        state <- update$state
        covariance <- update$covariance
        previous_regime <- current_regime
    }

    do.call(rbind, forecast_rows)
}


# Combine all forecast years and evaluate them against realized yields.
summarize_oos <- function(annual_forecasts, realized_yields) {
    monthly <- do.call(rbind, annual_forecasts)
    prediction_names <- grep("^pred_", names(monthly), value = TRUE)
    yield_names <- sub("^pred_", "", prediction_names)

    actual <- realized_yields[monthly$date, yield_names, drop = FALSE]
    names(actual) <- paste0("actual_", yield_names)
    errors <- as.matrix(actual) - as.matrix(monthly[, prediction_names, drop = FALSE])
    colnames(errors) <- paste0("error_", yield_names)
    monthly <- cbind(monthly, actual, errors)

    rmse <- data.frame(
        maturity = yield_names,
        rmse = sqrt(colMeans(errors^2, na.rm = TRUE)),
        row.names = NULL
    )
    list(monthly = monthly, rmse = rmse)
}
