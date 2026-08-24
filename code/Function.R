######################## Desrciption ###########################
# Paper: Tree-based Macro-Instrumented Regimes and the Yield Curve Dynamics
# Shared model, tree, and output functions for the revision.
#
# The formal entry is code/run_experiment.R. It sources the verified sampler
# and Chib modules in code/R/ after this file. The revision
# pipeline calls RunCollapsedMacroQChain() and run_revision_chib(); it does not
# call the legacy RunGibbsChain()/ChibMargLik() path retained below for shared
# helper compatibility.
#
# All main functions
#################################################################


# Conditional Gaussian parameters for the presample state F_pre given F_1.
#
# The model uses
#   F_pre ~ N(F0, P0)
#   F_1 | F_pre ~ N(init_A %*% F_pre, H_{z_1}).
# This helper keeps the fixed prior inputs F0/P0 distinct from the latent draw
# F_pre used in the transition residual for the H complete conditional.
build_presample_state_conditional <- function(F1, F0, P0, init_A, H1) {
    F1 <- as.numeric(F1)
    F0 <- as.numeric(F0)
    P0 <- symmetrize_matrix(P0)
    H1 <- symmetrize_matrix(H1)

    prior_precision <- solve(P0)
    innovation_precision_A <- solve(H1, init_A)
    posterior_precision <- symmetrize_matrix(
        prior_precision + t(init_A) %*% innovation_precision_A
    )
    posterior_covariance <- symmetrize_matrix(solve(posterior_precision))
    posterior_mean <- as.numeric(
        posterior_covariance %*% (
            prior_precision %*% F0 +
                t(init_A) %*% solve(H1, F1)
        )
    )

    if (is.null(tryCatch(chol(posterior_covariance), error = function(e) NULL))) {
        stop("Presample-state conditional covariance is not positive definite")
    }

    list(mean = posterior_mean, covariance = posterior_covariance)
}


# Draw the latent factor path F_{1:T} with forward filtering and backward sampling,
# followed by F_pre | F_1. F0 and P0 are fixed prior inputs, whereas F_pre is a
# latent state draw.
# Used by one_gibbs_step() in both the full Gibbs chain and every Chib reduced
# Gibbs chain. The returned forward_filter_loglik is a filtering diagnostic only;
# Chib's numerator likelihood is recomputed by KalmanLogLik(). ////////////
FFBS <- function(state, Pstate, init_A, Hlist, Q, Alist, mulist, regime, Lambda, T, y) {
    initial_mean <- as.numeric(state)
    initial_covariance <- symmetrize_matrix(Pstate)
    state_dim <- length(state)  
    a <- matrix(0, T, state_dim) # hat F(t|t-1)
    m <- matrix(0, T, state_dim) # F(t|t)
    R <- array(0, c(state_dim, state_dim, T)) # hat P(t|t-1)
    C <- array(0, c(state_dim, state_dim, T)) # P(t|t)
    F <- matrix(0, T, state_dim) # T*d
    forward_filter_loglik <- 0
    # forward kalman filter
    for (t in 1:T) {
        if (t == 1) {
            A <- init_A
        } else {
            r <- regime[t - 1] # regime
            A <- Alist[[r]] # regime from 0
        }

        u <- regime[t]
        H <- Hlist[[u]]
        mu <- mulist[[u]]

        filter_step <- kalman_forward_update(state, Pstate, A, H, Q, mu, Lambda, y[t, ])
        if (!filter_step$valid) {
            stop("FFBS forward filter encountered a non-positive-definite prediction covariance")
        }

        a[t, ] <- filter_step$a
        R[, , t] <- filter_step$R
        m[t, ] <- filter_step$m
        C[, , t] <- filter_step$C
        forward_filter_loglik <- forward_filter_loglik + filter_step$loglik

        state <- filter_step$m
        Pstate <- filter_step$C
    }

    F[T, ] <- mvrnorm(1, m[T, ], C[, , T])

    # backward sampling
    if (T > 1L) {
        for (t in seq.int(T - 1L, 1L)) {
            r <- regime[t]
            A <- Alist[[r]]

            u <- regime[t + 1L]
            H <- Hlist[[u]]

            tr_A <- t(A)
            bK <- C[, , t] %*% tr_A %*% solve(A %*% C[, , t] %*% tr_A + H)
            bm <- m[t, ] + bK %*% (F[t + 1L, ] - A %*% m[t, ]) # F{t|t,F(t+1)}
            bC <- symmetrize_matrix(C[, , t] - bK %*% A %*% C[, , t]) # P(t|t,F(t+1))

            F[t, ] <- mvrnorm(1, bm, bC)
        }
    }

    presample_params <- build_presample_state_conditional(
        F1 = F[1L, ],
        F0 = initial_mean,
        P0 = initial_covariance,
        init_A = init_A,
        H1 = Hlist[[regime[1L]]]
    )
    F_pre <- as.numeric(mvrnorm(
        1L,
        presample_params$mean,
        presample_params$covariance
    ))

    return(list(
        F = F,
        F_pre = F_pre,
        forward_filter_loglik = as.numeric(forward_filter_loglik)
    ))
}


# Run one forward-filter prediction/update step.
# Used by FFBS() for latent-state sampling diagnostics and by KalmanLogLik()
# for Chib's observed-data numerator, so both paths share the same likelihood
# and covariance algebra.
kalman_forward_update <- function(state, Pstate, A, H, Q, mu, Lambda, y_t) {
    obs_dim <- length(y_t)

    a_t <- as.vector(A %*% state)
    R_t <- symmetrize_matrix(A %*% Pstate %*% t(A) + H)

    LambdaR <- Lambda %*% R_t

    pred_mean <- as.vector(Lambda %*% a_t + Lambda %*% mu)
    pred_cov <- symmetrize_matrix(LambdaR %*% t(Lambda) + Q)
    
    chol_pred <- tryCatch(chol(pred_cov), error = function(e) NULL)
    if (is.null(chol_pred)) {
        return(list(valid = FALSE, loglik = -Inf))
    }

    innovation <- as.vector(y_t - pred_mean)
    solved <- forwardsolve(t(chol_pred), innovation)
    loglik <- -0.5 * obs_dim * log(2 * pi) - sum(log(diag(chol_pred))) - 0.5 * sum(solved^2)
    
    kalman_gain <- R_t %*% t(Lambda) %*% solve(pred_cov)
    m_t <- as.vector(a_t + kalman_gain %*% innovation)
    C_t <- symmetrize_matrix(R_t - kalman_gain %*% LambdaR)

    list(valid = TRUE, a = a_t, R = R_t, m = m_t, C = C_t, loglik = as.numeric(loglik))
}


# Remove tiny numerical asymmetry from covariance matrices before Cholesky or
# state propagation. This is only a numerical-stability operation.
symmetrize_matrix <- function(x) {
    0.5 * (x + t(x))
}


# Read a required global assigned by AssignExperimentGlobals().
# Used in Function.R helpers that are configured once per experiment but should
# fail loudly if the experiment context has not been initialized.
require_global <- function(name) {
    if (!exists(name, inherits = TRUE)) {
        stop(paste0("Required global variable is missing: ", name))
    }
    get(name, inherits = TRUE)
}


# Build the explicit dependency context shared by full and reduced Gibbs chains.
# This keeps prior hyperparameters and initial Kalman states out of lower-level
# complete conditional helpers, so those helpers do not silently read globals.
# //////// no init_mu,Q...... because they are not fixed across chains; 
# they are drawn in the sampler. //////////
BuildSamplerContext <- function(F0, P0, init_A) {
    list(
        F0 = F0,
        P0 = P0,
        init_A = init_A,
        mu0_pr = require_global("mu0_pr"),
        B0_pr = require_global("B0_pr"),
        invB0_pr = require_global("invB0_pr"),
        m0 = require_global("m0"),
        M0 = require_global("M0"),
        alpha = require_global("alpha"),
        beta = require_global("beta"),
        m_A = require_global("m_A"),
        V_A = require_global("V_A"),
        invV_A = require_global("invV_A"),
        lower_unif = require_global("lower_unif"),
        upper_unif = require_global("upper_unif"),
        d = require_global("d"),
        N = require_global("N"),
        p = require_global("p")
    )
}


# 13 maturities; if 3 macro factors, 3 yield latent factors; 16 rows and 6 cols in Lambda
# Construct the Nelson-Siegel loading matrix Lambda(lambda).
# Used by FFBS(), KalmanLogLik(), Gibbs conditional builders, fitted-yield
# construction, and OOS prediction.
def_lambda <- function(lambda) {
    yield_count <- require_global("n_yield_factors")
    if (yield_count != 3) {
        stop("def_lambda currently requires n_yield_factors = 3")
    }
    lambda_tau <- lambda * tau
    Lambda_yields <- matrix(0, nrow = len_tau, ncol = yield_count)
    Lambda_yields[, 1] <- rep(1, len_tau)
    Lambda_yields[, 2] <- (1 - exp(-lambda_tau)) / lambda_tau
    Lambda_yields[, 3] <- Lambda_yields[, 2] - exp(-lambda_tau)

    if (d < yield_count) {
        stop("d must be at least 3 in def_lambda")
    }

    Lambda <- matrix(0, nrow = N, ncol = d)
    Lambda[1:len_tau, 1:yield_count] <- Lambda_yields

    if (d > yield_count) {
        # Extra macro/latent blocks enter only non-yield rows.
        Lambda[(len_tau + 1):N, (yield_count + 1):d] <- diag(d - yield_count)
    }

    return(Lambda)
}


# Compute log(mean(exp(log_values))) without leaving the log scale.
# Used to average Chib ordinate density evaluations over retained draws.
log_mean_exp <- function(log_values) {
    if (length(log_values) == 0 || all(!is.finite(log_values))) {
        return(-Inf)
    }
    max_log <- max(log_values)
    max_log + log(mean(exp(log_values - max_log)))
}


# Multivariate normal log density with covariance validation.
# Used for normal complete conditional densities and normal prior terms.
dmvnorm_log <- function(x, mean, sigma) {
    x <- as.numeric(x)
    mean <- as.numeric(mean)
    sigma <- symmetrize_matrix(sigma)
    chol_sigma <- tryCatch(chol(sigma), error = function(e) NULL)
    if (is.null(chol_sigma)) {
        return(-Inf)
    }
    centered <- x - mean
    solved <- forwardsolve(t(chol_sigma), centered)
    quad <- sum(solved^2)
    log_det <- 2 * sum(log(diag(chol_sigma)))
    -0.5 * length(x) * log(2 * pi) - 0.5 * log_det - 0.5 * quad
}


# Inverse-Wishart log density for transition covariance matrices H.
# Used in the prior density and in Chib H ordinate evaluation.
# The input Sigma is the H value at which to evaluate the density; 
# the nu and scale_matrix are parameters for the inverse-Wishart distribution.
log_inverse_wishart_density <- function(Sigma, nu, scale_matrix) {
    Sigma <- symmetrize_matrix(Sigma)
    scale_matrix <- symmetrize_matrix(scale_matrix)
    if (!isSymmetric(Sigma)) {
        return(-Inf)
    }
    chol_sigma <- tryCatch(chol(Sigma), error = function(e) NULL)
    chol_scale <- tryCatch(chol(scale_matrix), error = function(e) NULL)
    if (is.null(chol_sigma) || is.null(chol_scale)) {
        return(-Inf)
    }
    p_dim <- nrow(Sigma)
    log_det_sigma <- 2 * sum(log(diag(chol_sigma)))
    log_det_scale <- 2 * sum(log(diag(chol_scale)))
    sigma_inv_scale <- solve(Sigma, scale_matrix)
    trace_term <- sum(diag(sigma_inv_scale))
    0.5 * nu * log_det_scale -
        0.5 * nu * p_dim * log(2) -
        log_multivariate_gamma(nu / 2, p_dim) -
        0.5 * (nu + p_dim + 1) * log_det_sigma -
        0.5 * trace_term
}


# Log multivariate gamma function in the inverse-Wishart normalizing constant.
# Used only by log_inverse_wishart_density().
log_multivariate_gamma <- function(a, p_dim) {
    p_dim * (p_dim - 1) / 4 * log(pi) + sum(lgamma(a + (1 - seq_len(p_dim)) / 2))
}


# Inverse-gamma log density for positive scalar variance components.
# Used for Q priors and Q complete conditional ordinates.
log_inverse_gamma_density <- function(x, shape, rate) {
    if (x <= 0) {
        return(-Inf)
    }
    shape * log(rate) - lgamma(shape) - (shape + 1) * log(x) - rate / x
}


# Observed-data Kalman log likelihood log p(y | theta).
# Used only for Chib's numerator and theta* selection; it does not draw F.
KalmanLogLik <- function(state, Pstate, init_A, Hlist, Q, Alist, mulist, regime, Lambda, T, y) {
    observed_loglik <- 0
    for (t in 1:T) {
        if (t == 1) {
            A <- init_A
        } else {
            A <- Alist[[regime[t - 1]]]
        }

        H <- Hlist[[regime[t]]]
        mu <- mulist[[regime[t]]]

        filter_step <- kalman_forward_update(state, Pstate, A, H, Q, mu, Lambda, y[t, ])
        if (!filter_step$valid) {
            return(-Inf)
        }

        observed_loglik <- observed_loglik + filter_step$loglik
        state <- filter_step$m
        Pstate <- filter_step$C
    }

    as.numeric(observed_loglik)
}


# Return the exact retained iteration indices implied by burnin, M, and thinning
# step. Used everywhere posterior draws are consumed, so burnin removal and
# thinning are handled in one explicit place.
make_retained_indices <- function(M, burnin, mcmc_step) {
    burnin + seq(from = mcmc_step, by = mcmc_step, length.out = M)
}


# Extract retained named draws from a RunGibbsChain() result.
# Used by Chib theta* selection, Chib ordinate averages, and IdentiParameter().
get_retained_draws <- function(sampler_result) {
    sampler_result$draws[sampler_result$retained_indices]
}


# Convert one named sampler draw into the theta object used by observed-data
# Chib. Latent augmentation draws such as F_path are intentionally excluded.
theta_from_draw <- function(draw) {
    list(
        Q = draw$Q,
        Hlist = draw$Hlist,
        Alist = draw$Alist,
        mulist = draw$mulist,
        lambda = as.numeric(draw$lambda)
    )
}


# Log prior density pi(theta) on the original parameter space.
# Used in Chib's numerator and theta* selection.
log_prior_theta <- function(theta, sampler_context) {
    log_prior <- 0
    K <- length(theta$Alist)

    for (k in seq_len(K)) {
        A <- theta$Alist[[k]]
        log_prior <- log_prior + dmvnorm_log(vec_A_transpose(A), sampler_context$m_A, sampler_context$V_A)

        log_prior <- log_prior + dmvnorm_log(theta$mulist[[k]], mean = sampler_context$mu0_pr, sigma = sampler_context$B0_pr)
        log_prior <- log_prior + log_inverse_wishart_density(theta$Hlist[[k]], sampler_context$m0, sampler_context$M0)
    }

    q_diag <- diag(theta$Q)
    if (any(q_diag <= 0)) {
        return(-Inf)
    }
    log_prior <- log_prior + sum(vapply(q_diag, log_inverse_gamma_density, numeric(1), shape = sampler_context$alpha, rate = sampler_context$beta))

    if (theta$lambda < sampler_context$lower_unif || theta$lambda > sampler_context$upper_unif) {
        return(-Inf)
    }
    log_prior <- log_prior + log(1 / (sampler_context$upper_unif - sampler_context$lower_unif))

    log_prior
}


# Measurement-equation residual quadratic for a proposed lambda value.
# Used by the lambda MH target kernel and the normalized lambda ordinate.
# This is the sum of (y_t - Lambda(lambda) %*% (F_t + mu_{regime[t]}))^T Q^{-1} (y_t - Lambda(lambda) %*% (F_t + mu_{regime[t]})) over t.
# Smaller values indicate a better measurement-equation fit, so the proposed
# lambda gets a larger conditional posterior kernel and is more likely to be
# accepted in the MH step.
lambda_residual_quadratic <- function(lambda_value, F_path, Q, mulist, regime, y, sampler_context) {
    if (!is.finite(lambda_value) || lambda_value < sampler_context$lower_unif || lambda_value > sampler_context$upper_unif) {
        return(Inf)
    }

    Lambda <- def_lambda(lambda_value)
    inv_Q <- 1 / diag(Q)
    total_quad <- 0
    T_obs <- nrow(y)

    for (t in seq_len(T_obs)) {
        y_t <- y[t, ]
        F_t <- F_path[t, ]
        r <- regime[t]
        mu_t <- mulist[[r]]
        residual_t <- y_t - as.vector(Lambda %*% (F_t + mu_t))
        total_quad <- total_quad + sum(inv_Q * residual_t^2)
    }

    as.numeric(total_quad)
}


# Unnormalized complete conditional log kernel for lambda.
# The prior is Uniform(lower_unif, upper_unif); the normal random-walk proposal
# is handled separately by sample_lambda_given_F_Q_mu().
log_lambda_conditional_kernel <- function(lambda_value, F_path, Q, mulist, regime, y, sampler_context) {
    if (!is.finite(lambda_value) || lambda_value < sampler_context$lower_unif || lambda_value > sampler_context$upper_unif) {
        return(-Inf)
    }

    # Lambda has a uniform prior on the original constrained interval.
    log(1 / (sampler_context$upper_unif - sampler_context$lower_unif)) -
        0.5 * lambda_residual_quadratic(lambda_value, F_path, Q, mulist, regime, y, sampler_context)
}


# Conditional posterior parameters for regime-specific transition covariance H_k.
# Used by sample_H_given_F_A() and log_H_conditional_density().
# Naming convention: variables listed after given_ are illustrative conditioning
# arguments, not an exhaustive list; the complete conditional may also depend on
# other fixed inputs, priors, and context terms used in the update.
build_H_conditional_params <- function(k, F_path, F_pre, Alist, regime, sampler_context) {
    if (is.null(F_pre) || length(F_pre) != sampler_context$d ||
        any(!is.finite(F_pre))) {
        stop("A finite latent F_pre draw is required for the H conditional")
    }
    G0 <- matrix(0, sampler_context$d, sampler_context$d)
    regime0 <- which(regime == k)
    T0 <- length(regime0)
    F0A <- as.numeric(
        F_path[1L, ] - sampler_context$init_A %*% as.numeric(F_pre)
    )

    for (t in regime0) {
        if (t == 1) {
            G0 <- G0 + tcrossprod(F0A)
        } else {
            r_prev <- regime[t - 1]
            A_prev <- Alist[[r_prev]]
            tempH <- as.numeric(F_path[t, ] - A_prev %*% F_path[t - 1, ])
            G0 <- G0 + tcrossprod(tempH)
        }
    }

    list(df = sampler_context$m0 + T0, scale = sampler_context$M0 + G0, T0 = T0, scatter = G0)
}


# Log inverse-Wishart complete conditional density of H_k.
# Used inside the reduced Gibbs average for Chib's H ordinate.
log_H_conditional_density <- function(H_value, k, F_path, F_pre, Alist, regime, sampler_context) {
    params <- build_H_conditional_params(
        k, F_path, F_pre, Alist, regime, sampler_context
    )
    log_inverse_wishart_density(H_value, params$df, params$scale)
}


# Conditional posterior parameters for diagonal measurement covariance Q.
# Used by sample_Q_given_F_mu_lambda() and log_Q_conditional_density().
build_Q_conditional_params <- function(F_path, mulist, lambda_value, regime, y, sampler_context) {
    Lambda <- def_lambda(lambda_value)
    mu_matrix <- sapply(regime, function(r) mulist[[r]])
    shape_vec <- rep(sampler_context$alpha + nrow(y) / 2, sampler_context$N)
    rate_vec <- rep(NA_real_, sampler_context$N)

    for (i in seq_len(sampler_context$N)) {
        Lambda_F_new <- Lambda[i, ] %*% t(F_path)
        Lambda_mu <- Lambda[i, ] %*% mu_matrix
        err <- y[, i] - Lambda_F_new - Lambda_mu
        sse_i <- sum(err^2)
        rate_vec[i] <- sampler_context$beta + sse_i / 2
    }

    list(shape = shape_vec, rate = rate_vec)
}


# Vectorize A^T in the same order used by the appendix derivation and sampler.
# Used by A conditional density evaluation.
vec_A_transpose <- function(A) {
    as.vector(t(A))
}


# Sufficient statistics for the regime-specific A block in regime k.
# Used by A conditional parameter construction.
build_A_conditional_stats <- function(k, F_path, Hlist, regime, sampler_context) {
    invHlist <- lapply(Hlist, solve)
    ctemp0 <- matrix(0, nrow = sampler_context$p, ncol = sampler_context$p)
    mtemp0 <- rep(0, sampler_context$p)
    regime0 <- which(regime == k)
    T_obs <- nrow(F_path)

    for (t in regime0) {
        if (t != T_obs) {
            r_next <- regime[t + 1]
            invH <- invHlist[[r_next]]
            ctemp0 <- ctemp0 + kronecker(invH, (F_path[t, ] %*% t(F_path[t, ])))
            mtemp0 <- mtemp0 + as.vector(F_path[t, ] %*% t(F_path[t + 1, ]) %*% invH)
        }
    }

    list(ctemp0 = ctemp0, mtemp0 = mtemp0, T0 = length(regime0))
}


# Conditional posterior parameters for vec(A_k^T) under the Minnesota prior.
# Used by sample_A_given_F_H() and log_A_conditional_density().
build_A_conditional_params <- function(k, F_path, Hlist, regime, sampler_context) {
    stats <- build_A_conditional_stats(k, F_path, Hlist, regime, sampler_context)
    Sigma <- solve(stats$ctemp0 + sampler_context$invV_A)
    mean_vec <- as.vector(Sigma %*% (stats$mtemp0 + sampler_context$invV_A %*% sampler_context$m_A))

    list(
        mean = mean_vec,
        sigma = Sigma,
        ctemp0 = stats$ctemp0,
        mtemp0 = stats$mtemp0,
        T0 = stats$T0
    )
}


# Gaussian complete conditional log density for A_k under the Minnesota prior.
# Used inside the reduced Gibbs average for Chib's A ordinate.
log_A_conditional_density <- function(A_value, k, F_path, Hlist, regime, sampler_context) {
    params <- build_A_conditional_params(k, F_path, Hlist, regime, sampler_context)
    dmvnorm_log(vec_A_transpose(A_value), params$mean, params$sigma)
}


# Draw the diagonal measurement covariance Q from its inverse-gamma complete
# conditional. Used in full and reduced Gibbs runs unless Q is fixed at Q*.
sample_Q_given_F_mu_lambda <- function(F_path, mulist, lambda_value, regime, y, sampler_context) {
    params <- build_Q_conditional_params(F_path, mulist, lambda_value, regime, y, sampler_context)
    q_diag <- 1 / rgamma(length(params$shape), shape = params$shape, rate = params$rate)
    diag(q_diag)
}


# Draw each regime-specific transition covariance H_k from its inverse-Wishart
# complete conditional. Used in full and reduced Gibbs runs unless H is fixed.
sample_H_given_F_A <- function(F_path, F_pre, Alist, regime, sampler_context) {
    K_regime <- length(unique(regime))
    Hlist_new <- vector("list", K_regime)
    for (k in seq_len(K_regime)) {
        params <- build_H_conditional_params(
            k, F_path, F_pre, Alist, regime, sampler_context
        )
        Hlist_new[[k]] <- solve(rwish(params$df, solve(params$scale)))
    }
    Hlist_new
}


# Draw each A_k directly from its Gaussian complete conditional.
sample_A_given_F_H <- function(F_path, Hlist, regime, sampler_context) {
    K_regime <- length(unique(regime))
    Alist_new <- vector("list", K_regime)

    for (k in seq_len(K_regime)) {
        params <- build_A_conditional_params(k, F_path, Hlist, regime, sampler_context)
        a_vec <- mvrnorm(1, params$mean, params$sigma)
        Alist_new[[k]] <- t(matrix(a_vec, sampler_context$d, sampler_context$d))
    }

    Alist_new
}


# Build the initial named sampler state from experiment initial values.
# Used by FirstSplit() before calling RunGibbsChain().
make_initial_sampler_state <- function(init_A, init_H, init_mu, init_Q, lambda0, regime) {
    K_regime <- length(unique(regime))
    list(
        Q = init_Q,
        Hlist = rep(list(init_H), K_regime),
        Alist = rep(list(init_A), K_regime),
        mulist = rep(list(init_mu), K_regime),
        lambda = lambda0,
        F_path = NULL,
        F_pre = NULL
    )
}


# Copy already-fixed theta* blocks into a Gibbs state.
# Used only by reduced Gibbs runs; it keeps latent F_path free.
copy_theta_to_state <- function(state, theta, fixed_blocks) {
    if ("Q" %in% fixed_blocks) state$Q <- theta$Q
    if ("H" %in% fixed_blocks) state$Hlist <- theta$Hlist
    if ("mu" %in% fixed_blocks) state$mulist <- theta$mulist
    if ("lambda" %in% fixed_blocks) state$lambda <- theta$lambda
    if ("A" %in% fixed_blocks) state$Alist <- theta$Alist
    state
}


# Convert the current sampler state into one retained draw.
# The draw is named to avoid the old positional x[[2]]/x[[6]] interface.
state_to_draw <- function(state) {
    list(
        Q = state$Q,
        Hlist = state$Hlist,
        Alist = state$Alist,
        mulist = state$mulist,
        lambda = state$lambda,
        F_path = state$F_path,
        F_pre = state$F_pre
    )
}


# Select theta* for Chib on the original parameter space.
# The rule is fixed: choose the retained draw with the largest observed-data
# posterior kernel, log p(y | theta) + log pi(theta).
SelectChibThetaStar <- function(sampler_result, regime, T, y, sampler_context) {
    retained_draws <- get_retained_draws(sampler_result)
    log_lik <- rep(NA_real_, length(retained_draws))
    log_prior <- rep(NA_real_, length(retained_draws))
    log_kernel <- rep(NA_real_, length(retained_draws))

    for (i in seq_along(retained_draws)) {
        theta_i <- theta_from_draw(retained_draws[[i]])
        Lambda_i <- def_lambda(theta_i$lambda)
        log_lik[[i]] <- KalmanLogLik(sampler_context$F0, sampler_context$P0, sampler_context$init_A, theta_i$Hlist, theta_i$Q, theta_i$Alist, theta_i$mulist, regime, Lambda_i, T, y)
        log_prior[[i]] <- log_prior_theta(theta_i, sampler_context)
        log_kernel[[i]] <- log_lik[[i]] + log_prior[[i]]
    }

    if (all(!is.finite(log_kernel))) {
        stop("No finite posterior kernel values were found for selecting theta_star.")
    }
    theta_star_idx <- which.max(log_kernel)
    theta_star <- theta_from_draw(retained_draws[[theta_star_idx]])

    list(
        theta_star_selection = "retained_draw_approx_posterior_mode",
        theta_star = theta_star,
        draw_star = retained_draws[[theta_star_idx]],
        log_lik_star = log_lik[[theta_star_idx]],
        log_prior_star = log_prior[[theta_star_idx]],
        log_kernel_star = log_kernel[[theta_star_idx]],
        log_kernel_draws = log_kernel,
        n_post = length(retained_draws)
    )
}

##################################### Split function  ######################################

# Build the fixed leaf-node to regime mapping used after a tree split.
# The mapping preserves the original modulo convention but computes it from a
# reference set of training leaf nodes, so OOS data will not relabel regimes
# based only on the leaves that happen to appear out of sample.
BuildRegimeMapping <- function(reference_leaf_nodes) {
    leaf_nodes <- sort(unique(as.integer(reference_leaf_nodes)))
    num_leaf_nodes <- length(leaf_nodes)
    if (num_leaf_nodes == 0) {
        stop("Cannot build regime mapping from an empty leaf-node set.")
    }
    data.frame(
        leaf_node = leaf_nodes,
        regime = leaf_nodes %% num_leaf_nodes + 1,
        stringsAsFactors = FALSE
    )
}


##################################### Identify parameter estimates #####################################
# identify A1, A2, A3 corresponding to regime 1, 2, 3, based on ins RMSE
# input: paras: hat.paras by SplitTree function; y: ins yields data; 
# i: order of years, i==1, save all rows in fitted  yields, i!=1, save the last 12 rows (last 12 months), 
# i==num_insyears (last ins year, all data), save all rows in fitted yields
# data: ins split data with regime, results by SplitTree function
# output: para_list, the parameter estimates corresponding to regimes

# Determine whether a matrix parameter's 95% credible interval excludes zero.
# Used by IdentiParameter() for A and H significance summaries.
Coverage95 <- function(para) {
    q025 <- apply(para, MARGIN = 2, quantile, prob = 0.025)
    q975 <- apply(para, MARGIN = 2, quantile, prob = 0.975)
    coverage95 <- (q025 < 0 & q975 > 0) | (q025 > 0 & q975 < 0)
    coverage95 <- matrix(coverage95, d, d)
    # if 95%CI contains 0, not contain 0 = TRUE, contain 0 = FALSE
    coverage95 <- !coverage95

    return(coverage95)
}

# Determine whether a vector parameter's 95% credible interval excludes zero.
# Used by IdentiParameter() for mu and diag(Q) summaries.
Coverage95_vec <- function(para) {
    q025 <- apply(para, MARGIN = 2, quantile, prob = 0.025)
    q975 <- apply(para, MARGIN = 2, quantile, prob = 0.975)
    coverage95 <- (q025 < 0 & q975 > 0) | (q025 > 0 & q975 < 0)
    # if 95%CI contains 0, not contain 0 = TRUE, contain 0 = FALSE
    coverage95 <- !coverage95

    return(coverage95)
}


# Return the spectral radius of a square matrix.
# Used by IdentiParameter() to summarize whether posterior A draws are stationary.
MatrixSpectralRadius <- function(A) {
    max(Mod(eigen(A, only.values = TRUE)$values))
}


# Convert retained Gibbs draws into posterior means, standard deviations,
# credible-interval flags, fitted yields, and the para_list consumed by output
# and prediction functions.
IdentiParameter <- function(data, hat.paras, y, i, num_insyears) {
    K <- length(unique(data$regime))
    retained_draws <- get_retained_draws(hat.paras)
    n_retained <- length(retained_draws)

    # Q is diagonal in this model. Posterior summaries are stored only as
    # matrices, so downstream code has one representation of Q.
    Q_draws <- lapply(retained_draws, function(x) diag(x$Q))
    Q_draws <- do.call(rbind, Q_draws)
    Q_mean <- diag(colMeans(Q_draws))
    print("measurement error covariance: ")
    print(round(diag(Q_mean), 4))

    Q_sd <- diag(apply(Q_draws, 2, sd))
    print("std of measurement error covariance: ")
    print(round(diag(Q_sd), 2))

    Q_sig95 <- diag(Coverage95_vec(Q_draws))
    print("coverage diagQ: ")
    print(diag(Q_sig95))

    H_mean_vec_list <- vector("list", K)
    H_mean_mat_list <- vector("list", K)
    H_sd_vec_list <- vector("list", K)
    H_sd_mat_list <- vector("list", K)
    H_cv_list <- vector("list", K)

    A_mean_list <- vector("list", K)
    A_sd_list <- vector("list", K)
    A_cv_list <- vector("list", K)
    A_stationary_count_list <- vector("list", K)
    A_non_stationary_count_list <- vector("list", K)
    A_stationary_ratio_list <- vector("list", K)
    A_mean_stationary_list <- vector("list", K)
    A_mean_spectral_radius_list <- vector("list", K)

    mu_mean_list <- vector("list", K)
    mu_sd_list <- vector("list", K)
    mu_cv_list <- vector("list", K)

    for (k in seq_len(K)) {
        internal_idx <- k - 1

        hat.Hklist <- lapply(retained_draws, function(x) as.vector(x$Hlist[[k]]))
        hat.Hklist <- do.call(rbind, hat.Hklist)
        hat.Hk <- hat.Hklist
        stopifnot(ncol(hat.Hk) == d * d)
        H_mean_vec_list[[k]] <- colMeans(hat.Hk)
        H_mean_mat_list[[k]] <- matrix(H_mean_vec_list[[k]], d, d)
        print(paste0("transition error covariance H", internal_idx, ": "))
        print(round(H_mean_mat_list[[k]], 4))

        H_sd_vec_list[[k]] <- apply(hat.Hk, 2, sd)
        H_sd_mat_list[[k]] <- matrix(H_sd_vec_list[[k]], d, d)
        print(paste0("std of transition error covariance H", internal_idx, ": "))
        print(round(H_sd_mat_list[[k]], 2))

        H_cv_list[[k]] <- Coverage95(hat.Hk)
        print(paste0("coverage H", internal_idx, ": "))
        print(H_cv_list[[k]])

        hat.Aklist <- lapply(retained_draws, function(x) as.vector(x$Alist[[k]]))
        hat.Aklist <- do.call(rbind, hat.Aklist)
        hat.Ak <- hat.Aklist
        stopifnot(ncol(hat.Ak) == d * d)
        A_mean_list[[k]] <- matrix(colMeans(hat.Ak), d, d)
        print(paste0("transition matrix A", internal_idx, " estimate: "))
        print(round(A_mean_list[[k]], 4))

        A_sd_list[[k]] <- matrix(apply(hat.Ak, 2, sd), d, d)
        print(paste0("std of transition matrix A", internal_idx, " estimate: "))
        print(round(A_sd_list[[k]], 2))

        A_cv_list[[k]] <- Coverage95(hat.Ak)
        print(paste0("coverage A", internal_idx, ": "))
        print(A_cv_list[[k]])

        A_stationary_flags <- vapply(
            seq_len(n_retained),
            function(draw_idx) {
                MatrixSpectralRadius(matrix(hat.Ak[draw_idx, ], d, d)) < 1
            },
            logical(1)
        )
        A_stationary_count_list[[k]] <- sum(A_stationary_flags)
        A_non_stationary_count_list[[k]] <- n_retained - A_stationary_count_list[[k]]
        A_stationary_ratio_list[[k]] <- A_stationary_count_list[[k]] / n_retained
        A_mean_spectral_radius_list[[k]] <- MatrixSpectralRadius(A_mean_list[[k]])
        A_mean_stationary_list[[k]] <- A_mean_spectral_radius_list[[k]] < 1

        print(paste0(
            "A", internal_idx, " stationary draws: ",
            A_stationary_count_list[[k]], "/", n_retained,
            " (ratio = ", round(A_stationary_ratio_list[[k]], 4), ")"
        ))
        print(paste0(
            "A", internal_idx, " non-stationary draws: ",
            A_non_stationary_count_list[[k]], "/", n_retained,
            " (ratio = ", round(1 - A_stationary_ratio_list[[k]], 4), ")"
        ))
        print(paste0(
            "posterior mean A", internal_idx, " stationary: ",
            A_mean_stationary_list[[k]],
            " | spectral radius = ",
            round(A_mean_spectral_radius_list[[k]], 4)
        ))

        hat.muklist <- lapply(retained_draws, function(x) unlist(x$mulist[[k]]))
        hat.muklist <- do.call(rbind, hat.muklist)
        hat.muk <- hat.muklist
        mu_mean_list[[k]] <- colMeans(hat.muk)
        print(paste0("factor mean mu", internal_idx, " estimate: "))
        print(round(mu_mean_list[[k]], 4))

        mu_sd_list[[k]] <- apply(hat.muk, 2, sd)
        print(paste0("std of factor mean mu", internal_idx, " estimate: "))
        print(round(mu_sd_list[[k]], 2))

        mu_cv_list[[k]] <- Coverage95_vec(hat.muk)
        print(paste0("coverage mu", internal_idx, ": "))
        print(mu_cv_list[[k]])
    }

    # lambda
    hat.lambdalist <- unlist(lapply(retained_draws, function(x) unlist(x$lambda)))
    hat.lambda.mean <- mean(hat.lambdalist)
    print("decay rate lambda: ")
    print(round(hat.lambda.mean, 4))

    rows <- dim(data)[1]
    hat.y <- matrix(0, nrow = rows, ncol = N)

    hat.Flist <- lapply(retained_draws, function(x) x$F_path)
    hat.F <- Reduce(`+`, hat.Flist) / n_retained
    hat.Lambda <- def_lambda(hat.lambda.mean)

    for (t in seq_len(rows)) {
        this_regime <- data$regime[t]
        mu <- mu_mean_list[[this_regime]]
        hat.y[t, ] <- hat.Lambda %*% hat.F[t, ] + hat.Lambda %*% mu
    }

    regime_parameters <- vector("list", K)
    for (k in seq_len(K)) {
        internal_idx <- k - 1
        regime_parameters[[k]] <- list(
            regime = k,
            internal_labels = list(
                A = paste0("A", internal_idx),
                H = paste0("H", internal_idx),
                mu = paste0("mu", internal_idx)
            ),
            A_mean = A_mean_list[[k]],
            A_sd = A_sd_list[[k]],
            A_sig95 = A_cv_list[[k]],
            A_stationary_count = A_stationary_count_list[[k]],
            A_non_stationary_count = A_non_stationary_count_list[[k]],
            A_stationary_ratio = A_stationary_ratio_list[[k]],
            A_non_stationary_ratio = 1 - A_stationary_ratio_list[[k]],
            A_mean_stationary = A_mean_stationary_list[[k]],
            A_mean_spectral_radius = A_mean_spectral_radius_list[[k]],
            H_mean = H_mean_mat_list[[k]],
            H_sd = H_sd_mat_list[[k]],
            H_sig95 = H_cv_list[[k]],
            mu_mean = mu_mean_list[[k]],
            mu_sd = mu_sd_list[[k]],
            mu_sig95 = mu_cv_list[[k]]
        )
    }
    names(regime_parameters) <- paste0("regime", seq_len(K))

    para_list <- list(
        hat_F = hat.F,
        hat_Lambda = hat.Lambda,
        last_ins_regime = data$regime[rows],
        ins_regime = data$regime,
        ins_leafnode = data$leafnode,
        regime_parameters = regime_parameters,
        shared_parameters = list(
            Q_mean = Q_mean,
            Q_sd = Q_sd,
            Q_sig95 = Q_sig95,
            lambda_mean = hat.lambda.mean
        )
    )

    for (k in seq_len(K)) {
        internal_idx <- k - 1
        para_list[[paste0("hat_A", k)]] <- A_mean_list[[k]]
        para_list[[paste0("hat_H", k)]] <- H_mean_vec_list[[k]]
        para_list[[paste0("hat_mu", k)]] <- mu_mean_list[[k]]

        para_list[[paste0("hat_A", internal_idx, "_sd")]] <- A_sd_list[[k]]
        para_list[[paste0("hat_H", internal_idx, "_sd")]] <- H_sd_vec_list[[k]]
        para_list[[paste0("hat_mu", internal_idx, "_sd")]] <- mu_sd_list[[k]]

        para_list[[paste0("hat_A", internal_idx, "_cv")]] <- A_cv_list[[k]]
        para_list[[paste0("hat_H", internal_idx, "_cv")]] <- H_cv_list[[k]]
        para_list[[paste0("hat_mu", internal_idx, "_cv")]] <- mu_cv_list[[k]]
    }
    
    if (i == 1) {
        fitted_y <- hat.y
    } else {
        fitted_y <- tail(hat.y, 12)
    }

    if (i == num_insyears) {
        fitted_y_onetree <- hat.y
    } else {
        fitted_y_onetree <- NULL
    }

    return(list(para_list = para_list, fitted_y = fitted_y, fitted_y_onetree = fitted_y_onetree))

}

# Return configured state factor names and validate their length.
# Used by output-table builders so matrices and vectors are labeled consistently.
GetStateFactorNames <- function() {
    state_names <- require_global("state_factor_names")
    if (length(state_names) != d) {
        stop("state_factor_names length must equal d.")
    }
    state_names
}

# Return configured yield factor names and validate them against n_yield_factors.
# Used by macro-spanning output.
GetYieldFactorNames <- function() {
    yield_names <- require_global("yield_factor_names")
    yield_count <- require_global("n_yield_factors")
    if (length(yield_names) != yield_count) {
        stop("yield_factor_names length must equal n_yield_factors.")
    }
    yield_names
}

# Return configured macro factor names.
# Used by macro-spanning output; zero macro factors are allowed.
GetMacroFactorNames <- function() {
    macro_names <- require_global("macro_factor_names")
    as.character(macro_names)
}

# Return configured observed variable names and validate them against N.
# Used for Q output sheet labels.
GetObservedNames <- function() {
    observed_names <- require_global("name_yields")
    if (length(observed_names) != N) {
        stop("name_yields length must equal N.")
    }
    observed_names
}

# Convert a split variable name to a presentation label.
# Used in regime-summary and tree-condition output tables.
FormatSplitVariableHuman <- function(split_var) {
    base_name <- gsub("_split$", "", split_var)
    configured_labels <- require_global("split_var_label_map")
    if (split_var %in% names(configured_labels)) {
        return(as.character(configured_labels[[split_var]]))
    }
    if (base_name %in% names(configured_labels)) {
        return(as.character(configured_labels[[base_name]]))
    }
    stop(paste0("No split variable label configured for: ", split_var))
}

# Extract the numeric cut value from the tree split record.
# Used by BuildLeafConditionPath().
ExtractSplitCutValue <- function(splitcut_obj) {
    if (is.data.frame(splitcut_obj) && "cut" %in% colnames(splitcut_obj)) {
        return(as.numeric(splitcut_obj$cut[1]))
    }
    if (is.list(splitcut_obj) && !is.null(splitcut_obj$cut)) {
        return(as.numeric(splitcut_obj$cut[1]))
    }
    as.numeric(splitcut_obj[1])
}

# Build the root-to-leaf condition path for one terminal node.
# Used by BuildRegimeContext() to document each regime's macro condition.
BuildLeafConditionPath <- function(treelist, leaf_node) {
    current_node <- as.integer(leaf_node)
    path_items <- list()

    while (current_node > 1) {
        parent_node <- floor(current_node / 2)
        parent_info <- treelist[[as.character(parent_node)]]
        if (is.null(parent_info) || isTRUE(parent_info$if_leaf)) {
            break
        }

        split_var <- as.character(parent_info$splitvar)
        cut_value <- ExtractSplitCutValue(parent_info$splitcut)
        operator <- if (current_node == 2 * parent_node) "<=" else ">"
        split_var_human <- FormatSplitVariableHuman(split_var)

        path_items[[length(path_items) + 1]] <- data.frame(
            parent_node = parent_node,
            child_node = current_node,
            split_order = parent_info$splitorder,
            split_var = split_var,
            split_var_human = split_var_human,
            operator = operator,
            cut_value = cut_value,
            condition_piece_machine = paste0(split_var, " ", operator, " ", cut_value),
            condition_piece_human = paste0(split_var_human, " ", operator, " ", cut_value),
            stringsAsFactors = FALSE
        )

        current_node <- parent_node
    }

    if (length(path_items) == 0) {
        return(data.frame(
            parent_node = integer(0),
            child_node = integer(0),
            split_order = integer(0),
            split_var = character(0),
            split_var_human = character(0),
            operator = character(0),
            cut_value = numeric(0),
            condition_piece_machine = character(0),
            condition_piece_human = character(0),
            stringsAsFactors = FALSE
        ))
    }

    path_df <- do.call(rbind, rev(path_items))
    rownames(path_df) <- NULL
    path_df
}

# Collapse a leaf path into a single machine-readable or human-readable string.
# Used by BuildRegimeContext().
CollapseConditionPath <- function(path_df, human = FALSE) {
    if (nrow(path_df) == 0) {
        return("Root")
    }
    pieces <- if (human) path_df$condition_piece_human else path_df$condition_piece_machine
    paste(pieces, collapse = if (human) " and " else " & ")
}

# Build all regime metadata from fitted data and tree structure.
# Used by SaveRegimeOutputs() before producing workbook and TeX outputs.
BuildRegimeContext <- function(data, treelist) {
    unique_leaf <- sort(unique(data$leafnode))
    mapping <- BuildRegimeMapping(unique_leaf)
    mapping <- mapping[order(mapping$regime), , drop = FALSE]
    mapping$parameter_block <- paste0("A", mapping$regime - 1, "/H", mapping$regime - 1, "/mu", mapping$regime - 1)
    mapping$A_label <- paste0("A", mapping$regime - 1)
    mapping$H_label <- paste0("H", mapping$regime - 1)
    mapping$mu_label <- paste0("mu", mapping$regime - 1)

    condition_machine <- character(nrow(mapping))
    condition_human <- character(nrow(mapping))
    path_detail <- list()

    for (i in seq_len(nrow(mapping))) {
        this_path <- BuildLeafConditionPath(treelist, mapping$leaf_node[i])
        if (nrow(this_path) > 0) {
            this_path$leaf_node <- mapping$leaf_node[i]
            this_path$regime <- mapping$regime[i]
            this_path$parameter_block <- mapping$parameter_block[i]
            path_detail[[length(path_detail) + 1]] <- this_path
        }
        condition_machine[i] <- CollapseConditionPath(this_path, human = FALSE)
        condition_human[i] <- CollapseConditionPath(this_path, human = TRUE)
    }

    mapping$condition_text_machine <- condition_machine
    mapping$condition_text_human <- condition_human

    path_df <- if (length(path_detail) == 0) data.frame() else do.call(rbind, path_detail)
    list(mapping = mapping, path_detail = path_df)
}

# Attach leaf/regime metadata to every in-sample month.
# Used by SaveRegimeOutputs() for the membership sheet and regime summaries.
BuildRegimeMonthMembership <- function(data, regime_context) {
    mapping <- regime_context$mapping
    membership <- merge(
        data[, c("date", "year", "month", "leafnode", "regime"), drop = FALSE],
        mapping[, c("leaf_node", "regime", "parameter_block", "condition_text_machine", "condition_text_human"), drop = FALSE],
        by.x = c("leafnode", "regime"),
        by.y = c("leaf_node", "regime"),
        all.x = TRUE,
        sort = FALSE
    )
    membership <- membership[, c("date", "year", "month", "leafnode", "regime", "parameter_block", "condition_text_machine", "condition_text_human")]
    colnames(membership)[4] <- "leaf_node"
    membership <- membership[order(membership$date), , drop = FALSE]
    rownames(membership) <- NULL
    membership
}

# Count how many months from each calendar year belong to each regime.
# Used by SaveRegimeOutputs().
BuildRegimeMonthCountByYear <- function(month_membership) {
    count_df <- aggregate(
        list(n_months = month_membership$month),
        by = list(year = month_membership$year, regime = month_membership$regime),
        FUN = length
    )
    count_df[order(count_df$year, count_df$regime), , drop = FALSE]
}

# Evaluate macro-spanning implications from posterior mean A matrices.
# Used by SaveRegimeOutputs() to report whether macro factors significantly
# enter yield-factor transition equations.
BuildMacroSpanningDetail <- function(para_list, regime_context) {
    mapping <- regime_context$mapping
    regime_parameters <- para_list$regime_parameters
    yield_names <- GetYieldFactorNames()
    macro_names <- GetMacroFactorNames()
    yield_count <- length(yield_names)

    if (length(macro_names) == 0) {
        summary_df <- data.frame(
            regime = seq_len(length(regime_parameters)),
            macro_spanning = "No macro factors",
            macro_to_yield_sig_count = 0,
            macro_to_yield_sig_links = "",
            stringsAsFactors = FALSE
        )
        return(list(detail = data.frame(), summary = summary_df))
    }

    detail_rows <- list()
    for (reg in seq_len(length(regime_parameters))) {
        param_obj <- regime_parameters[[reg]]
        A_mean <- param_obj$A_mean
        A_sd <- param_obj$A_sd
        A_sig <- param_obj$A_sig95
        leaf_node <- mapping$leaf_node[mapping$regime == reg]
        parameter_block <- mapping$parameter_block[mapping$regime == reg]

        for (i in seq_along(yield_names)) {
            for (j in seq_along(macro_names)) {
                col_idx <- yield_count + j
                sig_flag <- isTRUE(A_sig[i, col_idx])
                detail_rows[[length(detail_rows) + 1]] <- data.frame(
                    regime = reg,
                    leaf_node = leaf_node,
                    parameter_block = parameter_block,
                    yield_factor = yield_names[i],
                    macro_factor = macro_names[j],
                    A_mean = as.numeric(A_mean[i, col_idx]),
                    A_sd = as.numeric(A_sd[i, col_idx]),
                    sig95 = sig_flag,
                    link = paste0(macro_names[j], "->", yield_names[i]),
                    conclusion = if (sig_flag) "Significant" else "Not significant",
                    stringsAsFactors = FALSE
                )
            }
        }
    }

    detail_df <- do.call(rbind, detail_rows)
    summary_rows <- list()
    for (reg in sort(unique(detail_df$regime))) {
        reg_df <- detail_df[detail_df$regime == reg, , drop = FALSE]
        sig_links <- reg_df$link[reg_df$sig95]
        sig_count <- length(sig_links)
        summary_rows[[length(summary_rows) + 1]] <- data.frame(
            regime = reg,
            macro_spanning = if (sig_count == 0) "Satisfied" else "Not satisfied",
            macro_to_yield_sig_count = sig_count,
            macro_to_yield_sig_links = if (sig_count == 0) "" else paste(sig_links, collapse = "; "),
            stringsAsFactors = FALSE
        )
    }

    summary_df <- do.call(rbind, summary_rows)
    list(detail = detail_df, summary = summary_df)
}

# Combine regime mapping, month counts, and macro-spanning summaries.
# Used as the workbook summary sheet and as input for TeX comments.
BuildRegimeSummaryTable <- function(month_membership, regime_context, macro_summary) {
    mapping <- regime_context$mapping
    count_df <- aggregate(
        list(n_months = month_membership$month),
        by = list(regime = month_membership$regime),
        FUN = length
    )
    summary_df <- merge(mapping, count_df, by = "regime", all.x = TRUE, sort = FALSE)
    summary_df <- merge(summary_df, macro_summary, by = "regime", all.x = TRUE, sort = FALSE)
    summary_df$n_months[is.na(summary_df$n_months)] <- 0
    summary_df$macro_spanning[is.na(summary_df$macro_spanning)] <- ""
    summary_df$macro_to_yield_sig_count[is.na(summary_df$macro_to_yield_sig_count)] <- 0
    summary_df$macro_to_yield_sig_links[is.na(summary_df$macro_to_yield_sig_links)] <- ""
    summary_df[order(summary_df$regime), , drop = FALSE]
}

# Long-format posterior summary for A, H, or mu.
# Used in workbook sheets that are easier to filter/sort than matrix blocks.
BuildParameterLongTable <- function(para_list, regime_context, parameter_type = c("A", "H", "mu")) {
    parameter_type <- match.arg(parameter_type)
    mapping <- regime_context$mapping
    regime_parameters <- para_list$regime_parameters
    state_names <- GetStateFactorNames()
    rows <- list()

    for (reg in seq_len(length(regime_parameters))) {
        param_obj <- regime_parameters[[reg]]
        leaf_node <- mapping$leaf_node[mapping$regime == reg]
        parameter_block <- mapping$parameter_block[mapping$regime == reg]

        if (parameter_type %in% c("A", "H")) {
            mean_mat <- param_obj[[paste0(parameter_type, "_mean")]]
            sd_mat <- param_obj[[paste0(parameter_type, "_sd")]]
            sig_mat <- param_obj[[paste0(parameter_type, "_sig95")]]
            for (i in seq_len(nrow(mean_mat))) {
                for (j in seq_len(ncol(mean_mat))) {
                    rows[[length(rows) + 1]] <- data.frame(
                        regime = reg,
                        leaf_node = leaf_node,
                        parameter_block = parameter_block,
                        parameter = parameter_type,
                        row_factor = state_names[i],
                        col_factor = state_names[j],
                        mean = as.numeric(mean_mat[i, j]),
                        sd = as.numeric(sd_mat[i, j]),
                        sig95 = isTRUE(sig_mat[i, j]),
                        stringsAsFactors = FALSE
                    )
                }
            }
        } else {
            mean_vec <- as.numeric(param_obj$mu_mean)
            sd_vec <- as.numeric(param_obj$mu_sd)
            sig_vec <- as.logical(param_obj$mu_sig95)
            for (i in seq_along(mean_vec)) {
                rows[[length(rows) + 1]] <- data.frame(
                    regime = reg,
                    leaf_node = leaf_node,
                    parameter_block = parameter_block,
                    parameter = "mu",
                    row_factor = state_names[i],
                    col_factor = "value",
                    mean = mean_vec[i],
                    sd = sd_vec[i],
                    sig95 = isTRUE(sig_vec[i]),
                    stringsAsFactors = FALSE
                )
            }
        }
    }

    do.call(rbind, rows)
}

# Format a numeric or logical matrix for workbook output.
# Used by BuildMatrixSheet() and BuildQSheet().
FormatNumericMatrix <- function(x, digits = 4) {
    x_mat <- as.matrix(x)
    if (is.logical(x_mat)) {
        matrix(ifelse(x_mat, "TRUE", "FALSE"), nrow = nrow(x_mat), ncol = ncol(x_mat), dimnames = dimnames(x_mat))
    } else {
        matrix(format(round(x_mat, digits), nsmall = digits, trim = TRUE), nrow = nrow(x_mat), ncol = ncol(x_mat), dimnames = dimnames(x_mat))
    }
}

# Build one workbook sheet containing regime-specific A or H matrices.
# Used by SaveRegimeOutputs().
BuildMatrixSheet <- function(regime_context, para_list, parameter_type = c("A", "H"), measure = c("mean", "sd", "sig95"), digits = 4) {
    parameter_type <- match.arg(parameter_type)
    measure <- match.arg(measure)
    regime_parameters <- para_list$regime_parameters
    state_names <- GetStateFactorNames()
    out_rows <- list()

    for (reg in seq_len(length(regime_parameters))) {
        mapping_row <- regime_context$mapping[regime_context$mapping$regime == reg, , drop = FALSE]
        param_obj <- regime_parameters[[reg]]
        mat <- param_obj[[paste0(parameter_type, "_", measure)]]
        dimnames(mat) <- list(state_names, state_names)
        mat_fmt <- FormatNumericMatrix(mat, digits = digits)
        df <- data.frame(Row = rownames(mat_fmt), mat_fmt, check.names = FALSE, stringsAsFactors = FALSE)

        title_df <- as.data.frame(as.list(c(paste0("Regime ", reg, " (node ", mapping_row$leaf_node, ", ", mapping_row$parameter_block, ")"), rep("", ncol(df) - 1))), stringsAsFactors = FALSE)
        colnames(title_df) <- colnames(df)
        cond_df <- as.data.frame(as.list(c(paste0("Condition: ", mapping_row$condition_text_human), rep("", ncol(df) - 1))), stringsAsFactors = FALSE)
        colnames(cond_df) <- colnames(df)
        blank_df <- as.data.frame(as.list(rep("", ncol(df))), stringsAsFactors = FALSE)
        colnames(blank_df) <- colnames(df)

        out_rows[[length(out_rows) + 1]] <- title_df
        out_rows[[length(out_rows) + 1]] <- cond_df
        out_rows[[length(out_rows) + 1]] <- df
        out_rows[[length(out_rows) + 1]] <- blank_df
    }

    do.call(rbind, out_rows)
}

# Build one workbook sheet containing regime-specific mu vectors.
# Used by SaveRegimeOutputs().
BuildMuSheet <- function(regime_context, para_list, measure = c("mean", "sd", "sig95"), digits = 4) {
    measure <- match.arg(measure)
    regime_parameters <- para_list$regime_parameters
    state_names <- GetStateFactorNames()
    rows <- list()

    for (reg in seq_len(length(regime_parameters))) {
        mapping_row <- regime_context$mapping[regime_context$mapping$regime == reg, , drop = FALSE]
        param_obj <- regime_parameters[[reg]]
        vec <- param_obj[[paste0("mu_", measure)]]
        vec_fmt <- if (measure == "sig95") {
            ifelse(as.logical(vec), "TRUE", "FALSE")
        } else {
            format(round(as.numeric(vec), digits), nsmall = digits, trim = TRUE)
        }

        this_df <- data.frame(
            regime = reg,
            leaf_node = mapping_row$leaf_node,
            parameter_block = mapping_row$parameter_block,
            condition = mapping_row$condition_text_human,
            stringsAsFactors = FALSE
        )
        for (idx in seq_along(state_names)) {
            this_df[[state_names[idx]]] <- vec_fmt[idx]
        }
        rows[[length(rows) + 1]] <- this_df
    }

    do.call(rbind, rows)
}

# Build one workbook sheet for the shared Q matrix.
# Used by SaveRegimeOutputs().
BuildQSheet <- function(para_list, measure = c("mean", "sd", "sig95"), digits = 4) {
    measure <- match.arg(measure)
    shared_parameters <- para_list$shared_parameters
    mat <- shared_parameters[[paste0("Q_", measure)]]
    obs_names <- GetObservedNames()
    dimnames(mat) <- list(obs_names, obs_names)
    mat_fmt <- FormatNumericMatrix(mat, digits = digits)
    data.frame(Row = rownames(mat_fmt), mat_fmt, check.names = FALSE, stringsAsFactors = FALSE)
}

# Build one workbook sheet for shared scalar parameters.
# Used by SaveRegimeOutputs().
BuildSharedParameterSheet <- function(para_list, digits = 4) {
    data.frame(
        parameter = "lambda",
        value = format(round(para_list$shared_parameters$lambda_mean, digits), nsmall = digits, trim = TRUE),
        stringsAsFactors = FALSE
    )
}

# Build a text summary sheet explaining the final tree regimes.
# Used by SaveRegimeOutputs().
BuildSummaryTextSheet <- function(summary_df) {
    lines <- c()
    lines <- c(lines, paste0("Final leaf nodes: ", paste(summary_df$leaf_node[order(summary_df$regime)], collapse = ", ")), "")
    lines <- c(lines, "Regime-node mapping:")
    for (i in seq_len(nrow(summary_df))) {
        lines <- c(lines, paste0("Regime ", summary_df$regime[i], " -> node ", summary_df$leaf_node[i], " -> ", summary_df$parameter_block[i]))
    }
    lines <- c(lines, "Q and lambda are shared across regimes.", "")
    for (i in seq_len(nrow(summary_df))) {
        lines <- c(
            lines,
            paste0("Regime ", summary_df$regime[i], ":"),
            paste0("Condition: ", summary_df$condition_text_human[i]),
            paste0("Months: ", summary_df$n_months[i]),
            paste0("Macro-spanning: ", summary_df$macro_spanning[i]),
            paste0("Evidence: ", ifelse(nzchar(summary_df$macro_to_yield_sig_links[i]), summary_df$macro_to_yield_sig_links[i], "None")),
            ""
        )
    }
    data.frame(summary_text = lines, stringsAsFactors = FALSE)
}

# Build the workbook sheet containing root-to-leaf condition paths.
# Used by SaveRegimeOutputs().
BuildConditionPathSheet <- function(path_detail) {
    if (nrow(path_detail) == 0) {
        return(data.frame())
    }
    path_detail[order(path_detail$regime, path_detail$split_order), c(
        "regime", "leaf_node", "parameter_block", "split_order", "parent_node",
        "child_node", "split_var", "split_var_human", "operator", "cut_value",
        "condition_piece_machine", "condition_piece_human"
    )]
}

# Format a matrix into TeX bmatrix row strings.
# Used by MatrixToTexLines().
FormatMatrixForTex <- function(mat, digits = 4) {
    if (is.logical(mat)) {
        mat_fmt <- matrix(ifelse(mat, "1", "0"), nrow = nrow(mat), ncol = ncol(mat))
    } else {
        mat_fmt <- matrix(format(round(mat, digits), nsmall = digits, trim = TRUE), nrow = nrow(mat), ncol = ncol(mat))
    }
    apply(mat_fmt, 1, function(row) paste(row, collapse = " & "))
}

# Convert a matrix into TeX display-math lines.
# Used by BuildRegimeParameterTex().
MatrixToTexLines <- function(mat, tex_name, digits = 4) {
    mat_rows <- FormatMatrixForTex(mat, digits = digits)
    c(
        "\\[",
        paste0(tex_name, " ="),
        "\\begin{bmatrix}",
        c(paste0(mat_rows[-length(mat_rows)], " \\\\"), mat_rows[length(mat_rows)]),
        "\\end{bmatrix}",
        "\\]",
        ""
    )
}

# Convert a vector into TeX display-math lines.
# Used by BuildRegimeParameterTex().
VectorToTexLines <- function(vec, tex_name, digits = 4) {
    vec_fmt <- format(round(as.numeric(vec), digits), nsmall = digits, trim = TRUE)
    c(
        "\\[",
        paste0(tex_name, " ="),
        "\\begin{bmatrix}",
        c(paste0(vec_fmt[-length(vec_fmt)], " \\\\"), vec_fmt[length(vec_fmt)]),
        "\\end{bmatrix}",
        "\\]",
        ""
    )
}

# Build the TeX file containing posterior mean parameter matrices by regime.
# Used by SaveRegimeOutputs().
BuildRegimeParameterTex <- function(summary_df, para_list, digits = 4) {
    regime_parameters <- para_list$regime_parameters
    shared_parameters <- para_list$shared_parameters
    lines <- c("% Auto-generated regime parameter matrices", "")

    for (reg in seq_len(length(regime_parameters))) {
        mapping_row <- summary_df[summary_df$regime == reg, , drop = FALSE]
        param_obj <- regime_parameters[[reg]]
        lines <- c(
            lines,
            paste0("% Regime ", reg, " -> node ", mapping_row$leaf_node, " -> ", mapping_row$parameter_block),
            paste0("% Condition: ", mapping_row$condition_text_human),
            paste0("% Macro-spanning: ", mapping_row$macro_spanning,
                   ifelse(nzchar(mapping_row$macro_to_yield_sig_links),
                          paste0(" (", mapping_row$macro_to_yield_sig_links, ")"),
                          "")),
            ""
        )
        lines <- c(lines, MatrixToTexLines(param_obj$A_mean, paste0("A_{", reg - 1, "}"), digits = digits))
        lines <- c(lines, MatrixToTexLines(param_obj$H_mean, paste0("H_{", reg - 1, "}"), digits = digits))
        lines <- c(lines, VectorToTexLines(param_obj$mu_mean, paste0("\\mu_{", reg - 1, "}"), digits = digits))
    }

    lines <- c(lines, "% Shared parameters", "")
    lines <- c(lines, MatrixToTexLines(shared_parameters$Q_mean, "Q", digits = digits))
    lines <- c(lines, "\\[", paste0("\\lambda = ", format(round(shared_parameters$lambda_mean, digits), nsmall = digits, trim = TRUE)), "\\]", "")
    lines
}

# Make an Excel sheet name legal and within Excel's 31-character limit.
# Used by WriteWorkbookWithR().
SanitizeSheetName <- function(sheet_name) {
    sheet_name <- gsub("[\\\\/:?*\\[\\]]", "_", sheet_name)
    substr(sheet_name, 1, 31)
}

# Write all workbook sheets using openxlsx.
# Used by SaveRegimeOutputs(); openxlsx is required rather than silently skipped.
WriteWorkbookWithR <- function(sheet_list, xlsx_path) {
    if (!requireNamespace("openxlsx", quietly = TRUE)) {
        stop("R package 'openxlsx' is required to write the regime workbook.")
    }

    wb <- openxlsx::createWorkbook()
    safe_names_seen <- character(0)

    for (sheet_name in names(sheet_list)) {
        safe_name <- SanitizeSheetName(sheet_name)
        suffix_id <- 1
        while (safe_name %in% safe_names_seen) {
            suffix_id <- suffix_id + 1
            base_name <- substr(SanitizeSheetName(sheet_name), 1, max(1, 31 - nchar(suffix_id) - 1))
            safe_name <- paste0(base_name, "_", suffix_id)
        }
        safe_names_seen <- c(safe_names_seen, safe_name)

        sheet_df <- sheet_list[[sheet_name]]
        if (!is.data.frame(sheet_df)) {
            sheet_df <- as.data.frame(sheet_df, stringsAsFactors = FALSE)
        }

        openxlsx::addWorksheet(wb, safe_name)
        openxlsx::writeData(wb, safe_name, sheet_df, withFilter = FALSE)
        openxlsx::freezePane(wb, safe_name, firstActiveRow = 2, firstActiveCol = 1)

        if (ncol(sheet_df) > 0) {
            openxlsx::setColWidths(
                wb,
                safe_name,
                cols = seq_len(ncol(sheet_df)),
                widths = "auto"
            )
        }
    }

    openxlsx::saveWorkbook(wb, xlsx_path, overwrite = TRUE)
    TRUE
}

# Save regime summaries, workbook sheets, and TeX parameter matrices.
# Called by experiment_utils.R after SplitTree() and IdentiParameter().
SaveRegimeOutputs <- function(data, treelist, para_list, output_dir, file_prefix, digits = 4) {
    if (!dir.exists(output_dir)) {
        dir.create(output_dir, recursive = TRUE)
    }

    regime_context <- BuildRegimeContext(data, treelist)
    month_membership <- BuildRegimeMonthMembership(data, regime_context)
    count_by_year <- BuildRegimeMonthCountByYear(month_membership)
    macro_info <- BuildMacroSpanningDetail(para_list, regime_context)
    summary_df <- BuildRegimeSummaryTable(month_membership, regime_context, macro_info$summary)

    sheet_list <- list(
        summary = summary_df,
        summary_text = BuildSummaryTextSheet(summary_df),
        node_mapping = regime_context$mapping,
        condition_path = BuildConditionPathSheet(regime_context$path_detail),
        month_membership = month_membership,
        count_by_year = count_by_year,
        macrospanning = macro_info$detail,
        A_long = BuildParameterLongTable(para_list, regime_context, "A"),
        H_long = BuildParameterLongTable(para_list, regime_context, "H"),
        mu_long = BuildParameterLongTable(para_list, regime_context, "mu"),
        A_mean = BuildMatrixSheet(regime_context, para_list, "A", "mean", digits = digits),
        A_sd = BuildMatrixSheet(regime_context, para_list, "A", "sd", digits = digits),
        A_sig95 = BuildMatrixSheet(regime_context, para_list, "A", "sig95", digits = digits),
        H_mean = BuildMatrixSheet(regime_context, para_list, "H", "mean", digits = digits),
        H_sd = BuildMatrixSheet(regime_context, para_list, "H", "sd", digits = digits),
        H_sig95 = BuildMatrixSheet(regime_context, para_list, "H", "sig95", digits = digits),
        mu_mean = BuildMuSheet(regime_context, para_list, "mean", digits = digits),
        mu_sd = BuildMuSheet(regime_context, para_list, "sd", digits = digits),
        mu_sig95 = BuildMuSheet(regime_context, para_list, "sig95", digits = digits),
        Q_mean = BuildQSheet(para_list, "mean", digits = digits),
        Q_sd = BuildQSheet(para_list, "sd", digits = digits),
        Q_sig95 = BuildQSheet(para_list, "sig95", digits = digits),
        shared_params = BuildSharedParameterSheet(para_list, digits = digits)
    )

    xlsx_path <- file.path(output_dir, paste0(file_prefix, ".xlsx"))
    tex_path <- file.path(output_dir, paste0(file_prefix, "_parameter_matrices.tex"))
    xlsx_ok <- WriteWorkbookWithR(sheet_list, xlsx_path)
    writeLines(BuildRegimeParameterTex(summary_df, para_list, digits = digits), tex_path, useBytes = TRUE)

    list(
        summary = summary_df,
        month_membership = month_membership,
        count_by_year = count_by_year,
        macrospanning = macro_info$detail,
        workbook_path = xlsx_path,
        workbook_written = xlsx_ok,
        tex_path = tex_path
    )
}
