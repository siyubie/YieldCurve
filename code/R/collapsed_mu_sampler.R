chol_solve <- function(chol_upper, rhs) {
    backsolve(chol_upper, forwardsolve(t(chol_upper), rhs))
}

regime_selector <- function(regime_id, d, G) {
    out <- matrix(0, nrow = d, ncol = G * d)
    cols <- ((regime_id - 1L) * d + 1L):(regime_id * d)
    out[, cols] <- diag(d)
    out
}

mu_vector_to_list <- function(mu_vector, d, G) {
    lapply(seq_len(G), function(g) {
        idx <- ((g - 1L) * d + 1L):(g * d)
        as.numeric(mu_vector[idx])
    })
}

# Compute p(mu | y, A, H, Q, lambda, z) after integrating out F_{1:T}.
# The Kalman prediction mean is propagated as an affine function of stacked mu.
build_collapsed_mu_params_kalman <- function(Hlist, Q, Alist, lambda_value, regime, y, sampler_context) {
    T_obs <- nrow(y)
    d <- sampler_context$d
    G <- max(regime)
    if (!identical(sort(unique(regime)), seq_len(G))) {
        stop("Regime labels must be consecutive integers starting at one")
    }
    if (length(Hlist) != G || length(Alist) != G) {
        stop("Hlist and Alist must contain one entry per regime")
    }

    Lambda <- def_lambda(lambda_value)
    Gd <- G * d
    likelihood_precision <- matrix(0, nrow = Gd, ncol = Gd)
    likelihood_linear <- numeric(Gd)
    loglik_at_zero <- 0

    filtered_mean_zero <- as.numeric(sampler_context$F0)
    filtered_mu_coefficient <- matrix(0, nrow = d, ncol = Gd)
    filtered_covariance <- sampler_context$P0

    for (t in seq_len(T_obs)) {
        A_t <- if (t == 1L) sampler_context$init_A else Alist[[regime[[t - 1L]]]]
        H_t <- Hlist[[regime[[t]]]]

        predicted_mean_zero <- as.numeric(A_t %*% filtered_mean_zero)
        predicted_mu_coefficient <- A_t %*% filtered_mu_coefficient
        predicted_covariance <- symmetrize_matrix(A_t %*% filtered_covariance %*% t(A_t) + H_t)

        D_t <- regime_selector(regime[[t]], d, G)
        observation_mu_coefficient <- Lambda %*% (predicted_mu_coefficient + D_t)
        innovation_zero <- as.numeric(y[t, ] - Lambda %*% predicted_mean_zero)
        LambdaR <- Lambda %*% predicted_covariance
        innovation_covariance <- symmetrize_matrix(LambdaR %*% t(Lambda) + Q)
        chol_innovation <- tryCatch(chol(innovation_covariance), error = function(e) NULL)
        if (is.null(chol_innovation)) {
            stop("Collapsed-mu Kalman recursion encountered a non-positive-definite innovation covariance")
        }

        solved_innovation <- chol_solve(chol_innovation, innovation_zero)
        solved_coefficient <- chol_solve(chol_innovation, observation_mu_coefficient)
        likelihood_precision <- likelihood_precision + t(observation_mu_coefficient) %*% solved_coefficient
        likelihood_linear <- likelihood_linear + as.numeric(t(observation_mu_coefficient) %*% solved_innovation)
        loglik_at_zero <- loglik_at_zero - 0.5 * ncol(y) * log(2 * pi) -
            sum(log(diag(chol_innovation))) - 0.5 * sum(innovation_zero * solved_innovation)

        kalman_gain <- t(chol_solve(chol_innovation, LambdaR))
        filtered_mean_zero <- as.numeric(predicted_mean_zero + kalman_gain %*% innovation_zero)
        filtered_mu_coefficient <- predicted_mu_coefficient - kalman_gain %*% observation_mu_coefficient
        filtered_covariance <- symmetrize_matrix(predicted_covariance - kalman_gain %*% LambdaR)
    }

    prior_precision <- kronecker(diag(G), sampler_context$invB0_pr)
    prior_mean <- rep(as.numeric(sampler_context$mu0_pr), G)
    posterior_precision <- symmetrize_matrix(prior_precision + likelihood_precision)
    posterior_linear <- as.numeric(prior_precision %*% prior_mean + likelihood_linear)
    chol_posterior <- tryCatch(chol(posterior_precision), error = function(e) NULL)
    if (is.null(chol_posterior)) {
        stop("Collapsed-mu posterior precision is not positive definite")
    }
    posterior_mean <- as.numeric(chol_solve(chol_posterior, posterior_linear))
    posterior_covariance <- chol_solve(chol_posterior, diag(Gd))
    posterior_covariance <- symmetrize_matrix(posterior_covariance)

    list(
        mean = posterior_mean,
        sigma = posterior_covariance,
        precision = posterior_precision,
        linear = posterior_linear,
        likelihood_precision = symmetrize_matrix(likelihood_precision),
        likelihood_linear = likelihood_linear,
        loglik_at_zero = as.numeric(loglik_at_zero),
        chol_precision = chol_posterior,
        G = G,
        d = d
    )
}

sample_collapsed_mu_kalman <- function(Hlist, Q, Alist, lambda_value, regime, y, sampler_context) {
    params <- build_collapsed_mu_params_kalman(Hlist, Q, Alist, lambda_value, regime, y, sampler_context)
    noise <- as.numeric(backsolve(params$chol_precision, stats::rnorm(params$G * params$d)))
    mu_vector <- params$mean + noise
    list(
        mulist = mu_vector_to_list(mu_vector, params$d, params$G),
        mean = params$mean,
        sigma = params$sigma
    )
}

one_gibbs_step_collapsed_mu <- function(state, sampler_context, regime, T, y, lambda_proposal_variance) {
    mu_draw <- sample_collapsed_mu_kalman(
        Hlist = state$Hlist,
        Q = state$Q,
        Alist = state$Alist,
        lambda_value = state$lambda,
        regime = regime,
        y = y,
        sampler_context = sampler_context
    )
    state$mulist <- mu_draw$mulist

    Lambda <- def_lambda(state$lambda)
    listpost <- FFBS(
        sampler_context$F0,
        sampler_context$P0,
        sampler_context$init_A,
        state$Hlist,
        state$Q,
        state$Alist,
        state$mulist,
        regime,
        Lambda,
        T,
        y
    )
    state$F_path <- listpost$F
    state$F_pre <- listpost$F_pre

    state$Q <- sample_Q_given_F_mu_lambda(state$F_path, state$mulist, state$lambda, regime, y, sampler_context)
    state$Hlist <- sample_H_given_F_A(
        state$F_path, state$F_pre, state$Alist, regime, sampler_context
    )
    state$Alist <- sample_A_given_F_H(state$F_path, state$Hlist, regime, sampler_context)

    lambda_draw <- sample_lambda_given_F_Q_mu(
        state$lambda,
        state$F_path,
        state$Q,
        state$mulist,
        regime,
        y,
        lambda_proposal_variance,
        sampler_context
    )
    state$lambda <- lambda_draw$lambda

    list(
        state = state,
        forward_filter_loglik = listpost$forward_filter_loglik,
        lambda_accepted = lambda_draw$accepted,
        lambda_log_accept_ratio = lambda_draw$log_accept_ratio,
        collapsed_mu_mean = mu_draw$mean,
        collapsed_mu_sd = sqrt(diag(mu_draw$sigma))
    )
}

RunCollapsedMuGibbsChain <- function(initial_state, sampler_context, M, burnin, mcmc_step, regime, T, y, lambda_proposal_variance, rng_seed = NULL, chain_label = "collapsed_mu_full") {
    if (!is.null(rng_seed) && is.finite(rng_seed)) set.seed(as.integer(rng_seed))

    n_total <- burnin + mcmc_step * M
    retained_indices <- make_retained_indices(M, burnin, mcmc_step)
    Gd <- max(regime) * sampler_context$d
    draws <- vector("list", n_total)
    forward_filter_loglik <- rep(NA_real_, n_total)
    lambda_accepted <- rep(NA, n_total)
    lambda_log_accept_ratio <- rep(NA_real_, n_total)
    collapsed_mu_mean <- matrix(NA_real_, nrow = n_total, ncol = Gd)
    collapsed_mu_sd <- matrix(NA_real_, nrow = n_total, ncol = Gd)
    state <- initial_state

    message("[collapsed-gibbs] start ", chain_label, ": total=", n_total,
            ", burnin=", burnin, ", step=", mcmc_step, ", retained=", M)
    for (iter in seq_len(n_total)) {
        step_result <- one_gibbs_step_collapsed_mu(
            state = state,
            sampler_context = sampler_context,
            regime = regime,
            T = T,
            y = y,
            lambda_proposal_variance = lambda_proposal_variance
        )
        state <- step_result$state
        draws[[iter]] <- state_to_draw(state)
        forward_filter_loglik[[iter]] <- step_result$forward_filter_loglik
        lambda_accepted[[iter]] <- step_result$lambda_accepted
        lambda_log_accept_ratio[[iter]] <- step_result$lambda_log_accept_ratio
        collapsed_mu_mean[iter, ] <- step_result$collapsed_mu_mean
        collapsed_mu_sd[iter, ] <- step_result$collapsed_mu_sd

        if (iter %% max(1L, floor(n_total / 10L)) == 0L || iter == n_total) {
            message("[collapsed-gibbs] ", chain_label, " iter ", iter, "/", n_total)
        }
    }

    list(
        draws = draws,
        retained_indices = retained_indices,
        diagnostics = list(
            forward_filter_loglik = forward_filter_loglik,
            lambda_accepted = lambda_accepted,
            lambda_log_accept_ratio = lambda_log_accept_ratio,
            collapsed_mu_mean = collapsed_mu_mean,
            collapsed_mu_sd = collapsed_mu_sd
        ),
        config = list(
            M = M,
            burnin = burnin,
            mcmc_step = mcmc_step,
            n_total = n_total,
            lambda_proposal_variance = lambda_proposal_variance,
            rng_seed = rng_seed
        ),
        sampler_context = sampler_context
    )
}

# Dense stacked canonical form used only by validate_joint_block.R on short data.
build_collapsed_mu_params_schur_validation <- function(Hlist, Q, Alist, lambda_value, regime, y, sampler_context) {
    T_obs <- nrow(y)
    if (T_obs > 50L) stop("Schur validation is intentionally limited to at most 50 observations")
    d <- sampler_context$d
    G <- max(regime)
    Gd <- G * d
    Td <- T_obs * d
    Lambda <- def_lambda(lambda_value)
    inv_Q <- solve(Q)
    C_obs <- t(Lambda) %*% inv_Q %*% Lambda

    K_FF <- matrix(0, nrow = Td, ncol = Td)
    K_Fmu <- matrix(0, nrow = Td, ncol = Gd)
    h_F <- numeric(Td)
    K_mumu <- kronecker(diag(G), sampler_context$invB0_pr)
    h_mu <- as.numeric(K_mumu %*% rep(sampler_context$mu0_pr, G))
    f_idx <- function(t) ((t - 1L) * d + 1L):(t * d)

    for (t in seq_len(T_obs)) {
        idx_t <- f_idx(t)
        idx_mu <- ((regime[[t]] - 1L) * d + 1L):(regime[[t]] * d)
        b_t <- as.numeric(t(Lambda) %*% inv_Q %*% y[t, ])
        K_FF[idx_t, idx_t] <- K_FF[idx_t, idx_t] + C_obs
        K_Fmu[idx_t, idx_mu] <- K_Fmu[idx_t, idx_mu] + C_obs
        K_mumu[idx_mu, idx_mu] <- K_mumu[idx_mu, idx_mu] + C_obs
        h_F[idx_t] <- h_F[idx_t] + b_t
        h_mu[idx_mu] <- h_mu[idx_mu] + b_t
    }

    idx_1 <- f_idx(1L)
    H_1 <- Hlist[[regime[[1L]]]]
    R_1 <- symmetrize_matrix(sampler_context$init_A %*% sampler_context$P0 %*% t(sampler_context$init_A) + H_1)
    J_1 <- solve(R_1)
    a_1 <- as.numeric(sampler_context$init_A %*% sampler_context$F0)
    K_FF[idx_1, idx_1] <- K_FF[idx_1, idx_1] + J_1
    h_F[idx_1] <- h_F[idx_1] + as.numeric(J_1 %*% a_1)

    if (T_obs >= 2L) {
        for (t in 2:T_obs) {
            idx_t <- f_idx(t)
            idx_prev <- f_idx(t - 1L)
            A_t <- Alist[[regime[[t - 1L]]]]
            J_t <- solve(Hlist[[regime[[t]]]])
            K_FF[idx_t, idx_t] <- K_FF[idx_t, idx_t] + J_t
            K_FF[idx_prev, idx_prev] <- K_FF[idx_prev, idx_prev] + t(A_t) %*% J_t %*% A_t
            K_FF[idx_t, idx_prev] <- K_FF[idx_t, idx_prev] - J_t %*% A_t
            K_FF[idx_prev, idx_t] <- K_FF[idx_prev, idx_t] - t(A_t) %*% J_t
        }
    }

    K_FF <- symmetrize_matrix(K_FF)
    solved_h <- solve(K_FF, h_F)
    solved_cross <- solve(K_FF, K_Fmu)
    K_muF <- t(K_Fmu)
    posterior_precision <- symmetrize_matrix(K_mumu - K_muF %*% solved_cross)
    posterior_linear <- as.numeric(h_mu - K_muF %*% solved_h)

    list(
        precision = posterior_precision,
        linear = posterior_linear,
        K_FF = K_FF,
        K_Fmu = K_Fmu,
        K_mumu = K_mumu,
        h_F = h_F,
        h_mu = h_mu
    )
}
