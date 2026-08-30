######################## Revision experiment utilities ##################
# The formal entry is code/run_experiment.R, which calls
# run_revision_tree_experiment(). RunConfiguredExperiment() remains present
# because several shared output helpers were originally organized around it,
# but it is not the revision execution path.
# Configuration-driven experiment runner helpers for:
# - variable macro factor sets
# - variable split variables
# - 2-regime / 3-regime trees
# - Matlab-exported initial values interface
#######################################################################

# Read one optional scalar field from a one-row experiment config.
# Used only for intentionally optional fields such as tau_months/init_rds.
ScalarField <- function(row, field, default = NULL) {
    if (!field %in% names(row)) {
        return(default)
    }
    value <- row[[field]][1]
    if (length(value) == 0 || is.na(value)) {
        return(default)
    }
    value
}

# Read one required scalar field from a one-row experiment config.
# Used for model controls, priors, Chib settings, and sampler settings.
RequiredScalarField <- function(row, field) {
    if (!field %in% names(row)) {
        stop(paste0("Missing required config field: ", field))
    }
    value <- row[[field]][1]
    if (length(value) == 0 || is.na(value) || !nzchar(trimws(as.character(value)))) {
        stop(paste0("Required config field is empty: ", field))
    }
    value
}

# Extract one required field from a parsed list object such as init_package.json.
# This keeps initialization input strict: missing metadata is an input error, not
# a place where the code silently guesses a shape or storage order.
RequiredListField <- function(x, field, context) {
    if (is.null(x[[field]])) {
        stop(paste0("Missing required ", context, " field: ", field))
    }
    x[[field]]
}

# Parse semicolon-delimited config strings into character vectors.
# Used for macro variables, macro labels, split variables, and split labels.
ParseDelimitedField <- function(x, sep = ";") {
    if (is.null(x) || length(x) == 0 || all(is.na(x))) {
        return(character(0))
    }
    parts <- trimws(unlist(strsplit(as.character(x)[1], sep, fixed = TRUE)))
    parts[nzchar(parts)]
}

# Parse semicolon-delimited config strings into numeric vectors.
# Used for cut points and optional tau_months.
ParseNumericDelimitedField <- function(x, sep = ";") {
    parts <- ParseDelimitedField(x, sep = sep)
    if (length(parts) == 0) {
        return(numeric(0))
    }
    as.numeric(parts)
}

# Detect whether a path from the config is absolute.
# Used by ResolvePath() before joining paths with project_path.
IsAbsolutePathString <- function(path_value) {
    if (is.null(path_value) || length(path_value) == 0 || is.na(path_value)) {
        return(FALSE)
    }
    grepl("^(?:[A-Za-z]:[/\\\\]|/|\\\\\\\\)", as.character(path_value)[1])
}

# Resolve a config path relative to project_path unless it is already absolute.
# Used for input, output, initialization, and optional RDS paths.
ResolvePath <- function(base_path, path_value, default_relative = NULL) {
    if (is.null(path_value) || length(path_value) == 0 || is.na(path_value) || !nzchar(trimws(path_value))) {
        if (is.null(default_relative)) {
            return(NULL)
        }
        return(file.path(base_path, default_relative))
    }
    if (IsAbsolutePathString(path_value)) {
        return(as.character(path_value)[1])
    }
    file.path(base_path, as.character(path_value)[1])
}

# Convert output tags into filesystem-safe names.
# Used when building experiment output folders and log file paths.
SanitizeTag <- function(x) {
    x <- gsub("[^A-Za-z0-9._-]+", "_", x)
    x <- gsub("_+", "_", x)
    x <- gsub("^_|_$", "", x)
    if (!nzchar(x)) {
        "experiment"
    } else {
        x
    }
}

# Map macro variable names/labels to canonical state names.
# Used when constructing model-specific factor names and template initials.
CanonicalMacroKey <- function(var_name, label_name = NULL) {
    probe <- paste(c(var_name, label_name), collapse = " ")
    probe <- toupper(probe)
    if (grepl("FEDFUNDS|FFR|FED", probe)) {
        return("FEDFUNDS")
    }
    if (grepl("INFL|PCEPI|CPI|PC7", probe)) {
        return("Inflation")
    }
    if (grepl("OUTPUT|IP|CUMFNS|PC1", probe)) {
        return("Output")
    }
    if (!is.null(label_name) && nzchar(label_name)) {
        return(as.character(label_name))
    }
    as.character(var_name)
}

# Provide the internal template used only when init_source is template/default.
# Production runs normally use Matlab-exported JSON initial values.
DefaultTemplateBundle <- function() {
    state_names <- c("Level", "Slope", "Curvature", "Output", "Inflation", "FEDFUNDS")

    P0 <- matrix(c(
        7.6190, 0.4918, 2.5058, -0.0944, 0.0197, -0.0456,
        0.4918, 4.3171, 1.7963, 0.0626, 0.0055, 0.2453,
        2.5058, 1.7963, 6.9686, -0.2106, -0.0163, -0.0326,
        -0.0944, 0.0626, -0.2106, 0.6058, 0.0277, -0.0982,
        0.0197, 0.0055, -0.0163, 0.0277, 0.5115, -0.0088,
        -0.0456, 0.2453, -0.0326, -0.0982, -0.0088, 0.2885
    ), 6, 6, byrow = TRUE)
    dimnames(P0) <- list(state_names, state_names)

    init_H <- matrix(c(
        0.1215, -0.0763, -0.1409, 0.0022, -0.0319, 0.0095,
        -0.0763, 0.3112, 0.0624, -0.0381, 0.0052, 0.1277,
        -0.1409, 0.0624, 1.0218, -0.0335, -0.0119, -0.0786,
        0.0022, -0.0381, -0.0335, 0.5338, 0.0457, -0.0595,
        -0.0319, 0.0052, -0.0119, 0.0457, 0.4861, -0.0053,
        0.0095, 0.1277, -0.0786, -0.0595, -0.0053, 0.2344
    ), 6, 6, byrow = TRUE)
    dimnames(init_H) <- list(state_names, state_names)

    init_A <- matrix(c(
        0.9871, 0.0120, 0.0150, 0.0261, -0.0625, 0.1226,
        -0.0113, 0.9571, 0.0216, -0.0867, 0.0006, -0.0213,
        0.0387, 0.0386, 0.8896, -0.0671, 0.0529, -0.4600,
        -0.0009, 0.0539, -0.0397, 0.1985, 0.1513, -0.1912,
        0.0090, 0.0096, -0.0101, -0.0667, -0.1972, -0.1008,
        -0.0150, -0.0022, 0.0207, -0.0551, -0.0279, 0.3886
    ), 6, 6, byrow = TRUE)
    dimnames(init_A) <- list(state_names, state_names)

    list(
        state_names = state_names,
        yield_diag_q = c(0.0083, 0.0007, 0.0039, 0.0063, 0.0031, 0.0018, 0.0035, 0.0046, 0.0048, 0.0024, 0.0017, 0.0029, 0.0093),
        macro_q_named = c(Output = 0.6058, Inflation = 0.5115, FEDFUNDS = 0.2885),
        s_hat2_named = c(Level = 0.1215, Slope = 0.3112, Curvature = 1.0218, Output = 0.5338, Inflation = 0.4861, FEDFUNDS = 0.2344),
        F0 = c(Level = 0.2911, Slope = -0.1226, Curvature = 0.0636, Output = -0.0121, Inflation = 0.0017, FEDFUNDS = -0.0025),
        init_mu = c(Level = 6.3046, Slope = -1.9428, Curvature = -0.8749, Output = 0.0372, Inflation = 0.0000, FEDFUNDS = 0.0005),
        mu0_pr = c(Level = 6.3046, Slope = -1.9428, Curvature = -0.8749, Output = 0.0372, Inflation = 0.0000, FEDFUNDS = 0.0005),
        P0 = P0,
        init_H = init_H,
        init_A = init_A,
        M0_diag = c(Level = 2, Slope = 4, Curvature = 15, Output = 1, Inflation = 4, FEDFUNDS = 5),
        lambda0 = 0.04
    )
}

# Look up a named template value, otherwise use the explicitly supplied default.
# Used by template initialization builders for vectors and matrices.
LookupNamedOrDefault <- function(named_values, key, default_scalar) {
    if (!is.null(names(named_values)) && key %in% names(named_values)) {
        return(as.numeric(named_values[[key]]))
    }
    as.numeric(default_scalar)
}

# Build a vector aligned to the current model's state names.
# Used when adapting the default template to different macro factor sets.
BuildTemplateVector <- function(target_keys, template_vector, default_scalar = 0) {
    values <- vapply(target_keys, function(key) {
        LookupNamedOrDefault(template_vector, key, default_scalar)
    }, numeric(1))
    as.numeric(values)
}

# Build a square matrix aligned to the current model's state names.
# Used for template P0, H, and A when no external init package is provided.
BuildTemplateMatrix <- function(target_keys, template_matrix, default_diag, default_offdiag = 0) {
    n_dim <- length(target_keys)
    out <- matrix(default_offdiag, nrow = n_dim, ncol = n_dim)
    template_names <- rownames(template_matrix)

    for (i in seq_len(n_dim)) {
        for (j in seq_len(n_dim)) {
            key_i <- target_keys[i]
            key_j <- target_keys[j]
            if (!is.null(template_names) && key_i %in% template_names && key_j %in% template_names) {
                out[i, j] <- template_matrix[key_i, key_j]
            } else if (i == j) {
                first_default_diag <- if (length(default_diag) > 0 && !is.na(default_diag[[1]])) default_diag[[1]] else 1
                out[i, j] <- LookupNamedOrDefault(default_diag, key_i, first_default_diag)
            }
        }
    }
    out
}

# Convert one raw CSV config row into a typed experiment list.
# This is the single place where sampler, prior, Chib, and output controls are
# read before being assigned to the global objects used by Function.R.
NormalizeExperimentConfig <- function(config_row) {
    if (nrow(config_row) != 1) {
        stop("NormalizeExperimentConfig expects exactly one experiment row")
    }

    macro_vars <- ParseDelimitedField(RequiredScalarField(config_row, "macro_vars"))
    if (length(macro_vars) == 0) {
        stop("macro_vars must contain at least one variable")
    }

    macro_labels <- ParseDelimitedField(RequiredScalarField(config_row, "macro_labels"))
    if (length(macro_labels) != length(macro_vars)) {
        stop("macro_labels must have the same length as macro_vars")
    }

    split_vars <- ParseDelimitedField(RequiredScalarField(config_row, "split_vars"))
    if (length(split_vars) == 0) {
        stop("split_vars must contain at least one split variable")
    }

    split_labels <- ParseDelimitedField(RequiredScalarField(config_row, "split_var_labels"))
    if (length(split_labels) != length(split_vars)) {
        stop("split_var_labels must have the same length as split_vars")
    }

    cut_points <- ParseNumericDelimitedField(RequiredScalarField(config_row, "cut_points"))
    if (length(cut_points) == 0) {
        stop("cut_points must contain at least one numeric cut")
    }

    tau_values <- ParseNumericDelimitedField(RequiredScalarField(config_row, "tau_months"))
    if (length(tau_values) == 0) {
        stop("tau_months must contain at least one numeric maturity")
    }

    run_id <- as.character(RequiredScalarField(config_row, "run_id"))
    output_tag <- SanitizeTag(as.character(RequiredScalarField(config_row, "output_tag")))

    experiment <- list(
        run_id = run_id,
        active = as.integer(RequiredScalarField(config_row, "active")),
        model_name = as.character(RequiredScalarField(config_row, "model_name")),
        project_path = as.character(RequiredScalarField(config_row, "project_path")),
        data_file = as.character(RequiredScalarField(config_row, "data_file")),
        split_file = as.character(RequiredScalarField(config_row, "split_file")),
        macro_vars = macro_vars,
        macro_labels = macro_labels,
        split_vars = split_vars,
        split_var_labels = split_labels,
        target_regimes = as.integer(RequiredScalarField(config_row, "target_regimes")),
        ym_start = as.integer(RequiredScalarField(config_row, "ym_start")),
        ym_end = as.integer(RequiredScalarField(config_row, "ym_end")),
        year_start = as.integer(ScalarField(config_row, "year_start", NA_integer_)),
        year_end = as.integer(ScalarField(config_row, "year_end", NA_integer_)),
        first_trainyear = as.integer(RequiredScalarField(config_row, "first_trainyear")),
        cut_points = cut_points,
        seed = as.integer(RequiredScalarField(config_row, "seed")),
        M = as.integer(RequiredScalarField(config_row, "M")),
        burnin = as.integer(RequiredScalarField(config_row, "burnin")),
        step = as.integer(RequiredScalarField(config_row, "step")),
        min_num_regime = as.integer(RequiredScalarField(config_row, "min_num_regime")),
        marglik_lambda_grid_size = as.integer(RequiredScalarField(config_row, "marglik_lambda_grid_size")),
        lambda_proposal_variance = as.numeric(RequiredScalarField(config_row, "lambda_proposal_variance")),
        no_cores = as.integer(RequiredScalarField(config_row, "no_cores")),
        char_log = as.integer(RequiredScalarField(config_row, "char_log")),
        output_subdir = as.character(RequiredScalarField(config_row, "output_subdir")),
        output_tag = output_tag,
        init_source = tolower(as.character(RequiredScalarField(config_row, "init_source"))),
        init_dir = ScalarField(config_row, "init_dir", NA_character_),
        init_rds = ScalarField(config_row, "init_rds", NA_character_),
        tau = tau_values,
        prior_lambda_lower = as.numeric(RequiredScalarField(config_row, "prior_lambda_lower")),
        prior_lambda_upper = as.numeric(RequiredScalarField(config_row, "prior_lambda_upper")),
        prior_alpha = as.numeric(RequiredScalarField(config_row, "prior_alpha")),
        prior_beta = as.numeric(RequiredScalarField(config_row, "prior_beta")),
        prior_m0 = as.integer(RequiredScalarField(config_row, "prior_m0")),
        prior_B0_scale = as.numeric(RequiredScalarField(config_row, "prior_B0_scale")),
        prior_A_rho = as.numeric(RequiredScalarField(config_row, "prior_A_rho")),
        prior_A_kappa = as.numeric(RequiredScalarField(config_row, "prior_A_kappa"))
    )

    if (experiment$init_source %in% c("csv_dir", "matlab_csv", "matlab_dir")) {
        experiment$init_source <- "json_dir"
    }

    if (!(experiment$target_regimes %in% c(1L, 2L, 3L))) {
        stop("target_regimes must be 1, 2, or 3")
    }
    if (!(experiment$init_source %in% c("template", "default", "json_dir", "json_file", "rds"))) {
        stop("init_source must be one of template, default, json_dir, json_file, or rds")
    }
    if (experiment$prior_lambda_lower >= experiment$prior_lambda_upper) {
        stop("prior_lambda_lower must be strictly smaller than prior_lambda_upper")
    }
    if (!is.finite(experiment$lambda_proposal_variance) || experiment$lambda_proposal_variance <= 0) {
        stop("lambda_proposal_variance must be positive")
    }
    if (experiment$prior_B0_scale <= 0) {
        stop("prior_B0_scale must be positive")
    }
    if (!is.finite(experiment$prior_A_rho)) {
        stop("prior_A_rho must be finite")
    }
    if (!is.finite(experiment$prior_A_kappa) || experiment$prior_A_kappa <= 0) {
        stop("prior_A_kappa must be positive")
    }
    experiment
}

# Read the experiment CSV and optionally filter by run_id or active flag.
# Used by command-line experiment launchers before normalization.
ReadExperimentConfig <- function(config_path, run_id = NULL, active_only = FALSE) {
    config_df <- read.csv(config_path, stringsAsFactors = FALSE, check.names = FALSE)
    if (!is.null(run_id)) {
        config_df <- config_df[config_df$run_id == run_id, , drop = FALSE]
        if (nrow(config_df) == 0) {
            stop(paste0("run_id not found in config: ", run_id))
        }
    } else if (active_only && "active" %in% names(config_df)) {
        config_df <- config_df[as.integer(config_df$active) == 1, , drop = FALSE]
    }
    config_df
}

# Read and normalize exactly one experiment configuration.
# Used by one-run scripts and tests that should not launch multiple rows.
ReadSingleExperimentConfig <- function(config_path, run_id = NULL) {
    config_df <- ReadExperimentConfig(config_path, run_id = run_id, active_only = is.null(run_id))
    if (nrow(config_df) == 0) {
        stop("No experiment row available")
    }
    NormalizeExperimentConfig(config_df[1, , drop = FALSE])
}

# Build dimensions and names for the DNS/state-space model.
# Used before initialization, prior construction, and data loading.
BuildModelSpec <- function(experiment) {
    n_yield_factors <- 3
    macro_template_keys <- mapply(
        FUN = CanonicalMacroKey,
        var_name = experiment$macro_vars,
        label_name = experiment$macro_labels,
        USE.NAMES = FALSE
    )
    yield_factor_names <- c("Level", "Slope", "Curvature")
    state_factor_names <- c(yield_factor_names, experiment$macro_labels)
    len_tau <- length(experiment$tau)
    n_macro <- length(experiment$macro_vars)

    split_var_label_map <- setNames(experiment$split_var_labels, experiment$split_vars)

    list(
        tau = experiment$tau,
        len_tau = len_tau,
        n_yield_factors = n_yield_factors,
        n_macro = n_macro,
        d = n_yield_factors + n_macro,
        p = (n_yield_factors + n_macro)^2,
        N = len_tau + n_macro,
        macro_vars = experiment$macro_vars,
        macro_factor_names = experiment$macro_labels,
        macro_template_keys = macro_template_keys,
        yield_factor_names = yield_factor_names,
        state_factor_names = state_factor_names,
        name_yields = c(paste0(experiment$tau, "m"), experiment$macro_vars),
        split_var_label_map = split_var_label_map
    )
}

# Build template initial values matching the current model dimensions.
# Used only by LoadInitialValues() when init_source is template/default.
BuildDefaultInitialValues <- function(model_spec) {
    template <- DefaultTemplateBundle()
    state_keys <- c(template$state_names[1:3], model_spec$macro_template_keys)

    macro_q_diag <- vapply(model_spec$macro_template_keys, function(key) {
        LookupNamedOrDefault(template$macro_q_named, key, 0.5)
    }, numeric(1))
    s_hat2 <- BuildTemplateVector(state_keys, template$s_hat2_named, default_scalar = 0.5)

    list(
        F0 = BuildTemplateVector(state_keys, template$F0, default_scalar = 0),
        P0 = BuildTemplateMatrix(
            state_keys,
            template$P0,
            default_diag = c(Level = 7.6190, Slope = 4.3171, Curvature = 6.9686, Output = 0.6058, Inflation = 0.5115, FEDFUNDS = 0.2885),
            default_offdiag = 0
        ),
        init_A = BuildTemplateMatrix(
            state_keys,
            template$init_A,
            default_diag = c(Level = 0.9871, Slope = 0.9571, Curvature = 0.8896, Output = 0.1985, Inflation = -0.1972, FEDFUNDS = 0.3886),
            default_offdiag = 0
        ),
        init_H = BuildTemplateMatrix(
            state_keys,
            template$init_H,
            default_diag = c(Level = 0.1215, Slope = 0.3112, Curvature = 1.0218, Output = 0.5338, Inflation = 0.4861, FEDFUNDS = 0.2344),
            default_offdiag = 0
        ),
        init_mu = BuildTemplateVector(state_keys, template$init_mu, default_scalar = 0),
        init_Q = diag(c(template$yield_diag_q, macro_q_diag)),
        lambda0 = template$lambda0,
        s_hat2 = s_hat2
    )
}

# Build prior hyperparameters from the explicit experiment config.
# Used by AssignExperimentGlobals() so Function.R sees one consistent prior.
BuildPriorSpec <- function(experiment, model_spec, init_values) {
    m0_value <- as.integer(experiment$prior_m0)
    M0_diag <- round((m0_value + model_spec$d + 1) * diag(init_values$init_H))
    M0_diag[M0_diag < 1] <- 1
    B0_scale <- as.numeric(experiment$prior_B0_scale)
    B0_pr <- diag(rep(B0_scale, model_spec$d))
    rho <- rep(as.numeric(experiment$prior_A_rho), model_spec$d)
    kappa_A <- as.numeric(experiment$prior_A_kappa)
    s_hat2 <- as.numeric(init_values$s_hat2)
    M_A <- matrix(0, nrow = model_spec$d, ncol = model_spec$d)
    diag(M_A) <- rho
    V_A_diag <- numeric(model_spec$p)
    idx <- 1
    for (j in seq_len(model_spec$d)) {
        for (k in seq_len(model_spec$d)) {
            V_A_diag[idx] <- kappa_A * s_hat2[j] / s_hat2[k]
            idx <- idx + 1
        }
    }
    m_A <- as.vector(t(M_A))
    V_A <- diag(V_A_diag)
    invV_A <- diag(1 / V_A_diag)

    list(
        lower_unif = as.numeric(experiment$prior_lambda_lower),
        upper_unif = as.numeric(experiment$prior_lambda_upper),
        m0 = m0_value,
        M0 = diag(M0_diag),
        alpha = as.numeric(experiment$prior_alpha),
        beta = as.numeric(experiment$prior_beta),
        mu0_pr = as.numeric(init_values$init_mu),
        B0_pr = B0_pr,
        invB0_pr = solve(B0_pr),
        rho = rho,
        kappa_A = kappa_A,
        s_hat2 = s_hat2,
        M_A = M_A,
        m_A = m_A,
        V_A = V_A,
        invV_A = invV_A
    )
}

# Rebuild one matrix/vector from the Matlab-exported JSON array format.
# Used by ReadInitPackageJson() for F0, P0, A, H, mu, and Q.
RebuildInitArray <- function(x, force_vector = FALSE) {
    if (is.null(x)) {
        stop("Missing initialization payload")
    }
    if (is.atomic(x) && length(x) == 1 && !is.list(x)) {
        return(as.numeric(x))
    }
    data <- as.numeric(RequiredListField(x, "data", "initialization array"))
    nrow_value <- as.integer(RequiredListField(x, "nrow", "initialization array"))
    ncol_value <- as.integer(RequiredListField(x, "ncol", "initialization array"))
    order_value <- tolower(as.character(RequiredListField(x, "order", "initialization array")))
    byrow_value <- order_value == "row-major"
    rebuilt <- matrix(data, nrow = nrow_value, ncol = ncol_value, byrow = byrow_value)

    kind_value <- tolower(as.character(RequiredListField(x, "kind", "initialization array")))
    if (force_vector || identical(kind_value, "vector") || nrow_value == 1L || ncol_value == 1L) {
        return(as.numeric(rebuilt))
    }
    rebuilt
}

# Read the Matlab-exported initialization package.
# Used by LoadInitialValues() when init_source is json_dir or json_file.
ReadInitPackageJson <- function(json_path) {
    if (!requireNamespace("jsonlite", quietly = TRUE)) {
        stop("Package 'jsonlite' is required to read init_package.json")
    }
    if (!file.exists(json_path)) {
        stop(paste0("init_package.json not found: ", json_path))
    }
    payload <- jsonlite::fromJSON(json_path, simplifyVector = FALSE)
    list(
        F0 = RebuildInitArray(payload$F0, force_vector = TRUE),
        P0 = RebuildInitArray(payload$P0),
        init_A = RebuildInitArray(payload$init_A),
        init_H = RebuildInitArray(payload$init_H),
        init_mu = RebuildInitArray(payload$init_mu, force_vector = TRUE),
        init_Q = RebuildInitArray(payload$init_Q),
        lambda0 = as.numeric(payload$lambda0)[1],
        s_hat2 = RebuildInitArray(payload$s_hat2, force_vector = TRUE)
    )
}

# Stop if an initialization object contains non-finite values.
# Used by ValidateInitialValues() before the sampler sees any initial state.
ValidateFiniteArray <- function(x, name) {
    if (any(!is.finite(as.numeric(x)))) {
        stop(paste0(name, " contains non-finite values"))
    }
}

# Stop unless a covariance matrix is symmetric positive definite.
# Used for P0, H, and Q initialization because Cholesky-based filtering and
# density evaluation require proper covariance matrices.
ValidateSymmetricPositiveDefinite <- function(x, name) {
    if (!isTRUE(all.equal(x, t(x), tolerance = 1e-8))) {
        stop(paste0(name, " must be symmetric"))
    }
    chol_result <- tryCatch(chol(x), error = function(e) NULL)
    if (is.null(chol_result)) {
        stop(paste0(name, " must be positive definite"))
    }
}

# Validate one complete initialization package against the current model and
# experiment prior bounds. Used by every LoadInitialValues() branch before the
# values are assigned to globals or passed into the Gibbs sampler.
ValidateInitialValues <- function(init_values, model_spec, experiment) {
    stopifnot(length(init_values$F0) == model_spec$d)
    stopifnot(all(dim(init_values$P0) == c(model_spec$d, model_spec$d)))
    stopifnot(all(dim(init_values$init_A) == c(model_spec$d, model_spec$d)))
    stopifnot(all(dim(init_values$init_H) == c(model_spec$d, model_spec$d)))
    stopifnot(length(init_values$init_mu) == model_spec$d)
    stopifnot(all(dim(init_values$init_Q) == c(model_spec$N, model_spec$N)))
    stopifnot(length(init_values$lambda0) == 1)
    stopifnot(length(init_values$s_hat2) == model_spec$d)

    ValidateFiniteArray(init_values$F0, "F0")
    ValidateFiniteArray(init_values$P0, "P0")
    ValidateFiniteArray(init_values$init_A, "init_A")
    ValidateFiniteArray(init_values$init_H, "init_H")
    ValidateFiniteArray(init_values$init_mu, "init_mu")
    ValidateFiniteArray(init_values$init_Q, "init_Q")
    ValidateFiniteArray(init_values$lambda0, "lambda0")
    ValidateFiniteArray(init_values$s_hat2, "s_hat2")

    ValidateSymmetricPositiveDefinite(init_values$P0, "P0")
    ValidateSymmetricPositiveDefinite(init_values$init_H, "init_H")
    ValidateSymmetricPositiveDefinite(init_values$init_Q, "init_Q")

    if (init_values$lambda0 < experiment$prior_lambda_lower || init_values$lambda0 > experiment$prior_lambda_upper) {
        stop("lambda0 must lie inside [prior_lambda_lower, prior_lambda_upper]")
    }

    init_values
}

# Load and validate initial values according to experiment$init_source.
# This is the only entry point that should supply initials to Function.R.
LoadInitialValues <- function(experiment, model_spec) {
    source_type <- experiment$init_source

    if (source_type %in% c("template", "default")) {
        return(ValidateInitialValues(BuildDefaultInitialValues(model_spec), model_spec, experiment))
    }

    if (source_type == "json_dir") {
        init_dir <- ResolvePath(experiment$project_path, experiment$init_dir, default_relative = NULL)
        if (is.null(init_dir) || !dir.exists(init_dir)) {
            stop("init_dir does not exist for json_dir initial values")
        }
        json_path <- file.path(init_dir, "init_package.json")
        if (!file.exists(json_path)) {
            stop("init_dir must contain init_package.json when init_source = json_dir")
        }
        init_values <- ReadInitPackageJson(json_path)
        return(ValidateInitialValues(init_values, model_spec, experiment))
    }

    if (source_type == "json_file") {
        init_json_path <- ResolvePath(experiment$project_path, experiment$init_dir, default_relative = NULL)
        if (is.null(init_json_path) || !file.exists(init_json_path)) {
            stop("init_dir must point to an existing init_package.json when init_source = json_file")
        }
        init_values <- ReadInitPackageJson(init_json_path)
        return(ValidateInitialValues(init_values, model_spec, experiment))
    }

    if (source_type == "rds") {
        init_rds_path <- ResolvePath(experiment$project_path, experiment$init_rds, default_relative = NULL)
        if (is.null(init_rds_path) || !file.exists(init_rds_path)) {
            stop("init_rds does not exist for rds initial values")
        }
        init_values <- readRDS(init_rds_path)
        return(ValidateInitialValues(init_values, model_spec, experiment))
    }

    stop(paste0("Unsupported init_source: ", source_type))
}

# Build all output directories for one experiment run.
# Used before logging, saving snapshots, and writing diagnostics.
BuildOutputPaths <- function(experiment) {
    output_root <- ResolvePath(experiment$project_path, experiment$output_subdir)
    run_root <- file.path(output_root, experiment$output_tag)

    list(
        run_root = run_root,
        inputpath = file.path(experiment$project_path, "Data"),
        outputpath = file.path(run_root, "Onetree_paraMCMCsample"),
        RData_path = file.path(run_root, "Onetree_paraMCMCsample", "RData"),
        RegimeOutput_path = file.path(run_root, "Onetree_paraMCMCsample", "RegimeOutputs")
    )
}

# Create output directories required by one experiment.
# Used once at the start of RunConfiguredExperiment().
CreateOutputDirectories <- function(output_paths) {
    dirs <- c(output_paths$run_root, output_paths$outputpath, output_paths$RData_path, output_paths$RegimeOutput_path)
    for (dir_i in dirs) {
        if (!dir.exists(dir_i)) {
            dir.create(dir_i, recursive = TRUE, showWarnings = FALSE)
        }
    }
}

# Save the normalized experiment config alongside outputs.
# Used for reproducibility of the exact run settings.
SaveExperimentConfigUsed <- function(experiment, output_paths) {
    config_df <- data.frame(
        field = names(experiment),
        value = vapply(experiment, function(x) {
            if (length(x) == 0 || all(is.na(x))) {
                return("")
            }
            paste(as.character(x), collapse = ";")
        }, character(1)),
        stringsAsFactors = FALSE
    )
    write.csv(config_df, file.path(output_paths$run_root, "experiment_config_used.csv"), row.names = FALSE)
}

# Redirect console output to a run log when char_log = 1.
# Kept intentionally because long MCMC runs need visible progress logs.
StartExperimentLogging <- function(experiment, output_paths) {
    log_path <- file.path(output_paths$run_root, "log.txt")
    log_con <- file(log_path, open = "wt")
    sink(log_con, split = FALSE)
    sink(log_con, type = "message")
    cat(paste0("===== Experiment Log Start =====\n"))
    cat(paste0("run_id: ", experiment$run_id, "\n"))
    cat(paste0("timestamp_start: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n"))
    cat(paste0("project_path: ", experiment$project_path, "\n"))
    cat(paste0("output_root: ", output_paths$run_root, "\n"))
    cat(paste0("================================\n\n"))
    list(
        path = log_path,
        connection = log_con
    )
}

# Close the run log connection opened by StartExperimentLogging().
# Used at the end of RunConfiguredExperiment() and on early errors.
StopExperimentLogging <- function(log_state) {
    if (is.null(log_state) || is.null(log_state$connection)) {
        return(invisible(NULL))
    }
    log_con <- log_state$connection
    is_open <- tryCatch(isOpen(log_con), error = function(...) FALSE)
    if (isTRUE(is_open)) {
        footer_lines <- c(
            "",
            "===== Experiment Log End =====",
            paste0("timestamp_end: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"))
        )
        try(writeLines(footer_lines, con = log_con), silent = TRUE)
        try(flush(log_con), silent = TRUE)
    }
    try(sink(type = "message"), silent = TRUE)
    try(sink(), silent = TRUE)
    if (isTRUE(is_open)) {
        try(close(log_con), silent = TRUE)
    }
    invisible(NULL)
}

# Assign the normalized experiment, prior, init, and output objects globally.
# Function.R uses these globals inside the sampler and Chib density routines.
AssignExperimentGlobals <- function(experiment, model_spec, prior_spec, init_values, output_paths) {
    global_items <- list(
        model_name = experiment$model_name,
        path = experiment$project_path,
        inputpath = output_paths$inputpath,
        outputpath = paste0(output_paths$outputpath, "/"),
        RData_path = paste0(output_paths$RData_path, "/"),
        RegimeOutput_path = paste0(output_paths$RegimeOutput_path, "/"),
        tau = model_spec$tau,
        len_tau = model_spec$len_tau,
        n_yield_factors = model_spec$n_yield_factors,
        macro_vars = model_spec$macro_vars,
        macro_factor_names = model_spec$macro_factor_names,
        yield_factor_names = model_spec$yield_factor_names,
        state_factor_names = model_spec$state_factor_names,
        split_var_label_map = model_spec$split_var_label_map,
        name_yields = model_spec$name_yields,
        d = model_spec$d,
        p = model_spec$p,
        N = model_spec$N,
        F0 = init_values$F0,
        P0 = init_values$P0,
        init_A = init_values$init_A,
        init_H = init_values$init_H,
        init_mu = init_values$init_mu,
        init_Q = init_values$init_Q,
        lambda0 = init_values$lambda0,
        lower_unif = prior_spec$lower_unif,
        upper_unif = prior_spec$upper_unif,
        m0 = prior_spec$m0,
        M0 = prior_spec$M0,
        alpha = prior_spec$alpha,
        beta = prior_spec$beta,
        mu0_pr = prior_spec$mu0_pr,
        B0_pr = prior_spec$B0_pr,
        invB0_pr = prior_spec$invB0_pr,
        rho = prior_spec$rho,
        kappa_A = prior_spec$kappa_A,
        s_hat2 = prior_spec$s_hat2,
        M_A = prior_spec$M_A,
        m_A = prior_spec$m_A,
        V_A = prior_spec$V_A,
        invV_A = prior_spec$invV_A,
        marglik_lambda_grid_size = experiment$marglik_lambda_grid_size,
        lambda_proposal_variance = experiment$lambda_proposal_variance
    )
    list2env(global_items, envir = .GlobalEnv)
    invisible(global_items)
}

# Load yield/macro data and split variables for one configured experiment.
# Used immediately before FirstSplit()/SplitTree() are called.
LoadExperimentData <- function(experiment, model_spec, inputpath) {
    yields_path <- file.path(inputpath, experiment$data_file)
    split_path <- file.path(inputpath, experiment$split_file)

    yields_date <- read.csv(yields_path, stringsAsFactors = FALSE)
    yields_date$date <- as.Date(paste0(yields_date$date, "01"), format = "%Y%m%d")
    yields_date$year <- as.numeric(format(yields_date$date, "%Y"))
    yields_date$month <- as.numeric(format(yields_date$date, "%m"))
    yields_date$ym <- as.numeric(format(yields_date$date, "%Y%m"))

    if (!is.na(experiment$ym_start)) {
        yields_date <- yields_date[yields_date$ym >= experiment$ym_start, , drop = FALSE]
    } else if (!is.na(experiment$year_start)) {
        yields_date <- yields_date[yields_date$year >= experiment$year_start, , drop = FALSE]
    }
    if (!is.na(experiment$ym_end)) {
        yields_date <- yields_date[yields_date$ym <= experiment$ym_end, , drop = FALSE]
    } else if (!is.na(experiment$year_end)) {
        yields_date <- yields_date[yields_date$year <= experiment$year_end, , drop = FALSE]
    }

    split_df <- read.csv(split_path, stringsAsFactors = FALSE)
    missing_split <- setdiff(experiment$split_vars, colnames(split_df))
    if (length(missing_split) > 0) {
        stop(paste0("Missing split variables in split file: ", paste(missing_split, collapse = ", ")))
    }

    if (!all(c("date", "year", "month") %in% colnames(split_df))) {
        if (nrow(split_df) != nrow(yields_date)) {
            stop("split file must have date/year/month columns or match filtered yield data row count")
        }
        split_df$date <- yields_date$date
        split_df$year <- yields_date$year
        split_df$month <- yields_date$month
        split_df$ym <- yields_date$ym
    } else {
        split_df$date <- as.Date(split_df$date)
        if (!"year" %in% colnames(split_df)) {
            split_df$year <- as.numeric(format(split_df$date, "%Y"))
        }
        if (!"month" %in% colnames(split_df)) {
            split_df$month <- as.numeric(format(split_df$date, "%m"))
        }
        split_df$ym <- as.numeric(format(split_df$date, "%Y%m"))
    }

    split_keep <- unique(c("date", "year", "month", "ym", experiment$split_vars))
    split_df <- split_df[, split_keep, drop = FALSE]
    yields_char <- merge(yields_date, split_df, by = c("date", "year", "month", "ym"))
    colnames(yields_char) <- gsub("^X(\\d+)\\.m$", "\\1m", colnames(yields_char))

    missing_obs <- setdiff(model_spec$name_yields, colnames(yields_char))
    if (length(missing_obs) > 0) {
        stop(paste0("Missing observed variables in merged data: ", paste(missing_obs, collapse = ", ")))
    }

    list(
        yields_date = yields_date,
        yields_char = yields_char
    )
}

# Execute one fully normalized experiment from setup through tree search.
# This is the main runner called by script/parallel launch utilities.
RunConfiguredExperiment <- function(experiment, code_dir, output_paths = NULL, log_state = NULL) {
    if (!(experiment$target_regimes %in% c(2, 3))) {
        stop("target_regimes must be 2 or 3")
    }

    model_spec <- BuildModelSpec(experiment)
    init_values <- LoadInitialValues(experiment, model_spec)
    prior_spec <- BuildPriorSpec(experiment, model_spec, init_values)
    if (is.null(output_paths)) {
        output_paths <- BuildOutputPaths(experiment)
    }

    CreateOutputDirectories(output_paths)
    if (is.null(log_state)) {
        log_state <- StartExperimentLogging(experiment, output_paths)
        on.exit({
            StopExperimentLogging(log_state)
        }, add = TRUE)
    }
    SaveExperimentConfigUsed(experiment, output_paths)
    global_items <- AssignExperimentGlobals(experiment, model_spec, prior_spec, init_values, output_paths)

    data_obj <- LoadExperimentData(experiment, model_spec, output_paths$inputpath)
    yields_char <- data_obj$yields_char
    years <- sort(unique(yields_char$year))
    num_regimes <- paste0(experiment$target_regimes, "regimes")

    runtime_items <- list(
        candidate = expand.grid(cut = experiment$cut_points, var = experiment$split_vars, stringsAsFactors = FALSE),
        total_T = nrow(data_obj$yields_date),
        mcmc_step = experiment$step,
        M = experiment$M,
        burnin = experiment$burnin,
        marglik_lambda_grid_size = experiment$marglik_lambda_grid_size,
        lambda_proposal_variance = experiment$lambda_proposal_variance,
        min_num_regime = experiment$min_num_regime,
        no_cores = experiment$no_cores,
        max_leafnode = experiment$target_regimes,
        char_log = experiment$char_log
    )
    runtime_items$num_cand <- nrow(runtime_items$candidate)
    list2env(runtime_items, envir = .GlobalEnv)

    print(paste0("Start ", Sys.time(), " | run_id=", experiment$run_id))
    print(paste0("experiment log path: ", log_state$path))
    print("Observed variables:")
    print(name_yields)
    print("Split variables:")
    print(experiment$split_vars)
    print("Set candidate:")
    print(candidate)

    first_trainyear <- experiment$first_trainyear
    minyear <- min(years)
    temp1 <- years[which(years < (minyear + first_trainyear))]
    all_oosyears <- years[which(years >= (minyear + first_trainyear))]
    window_insyears <- c(temp1[length(temp1)], all_oosyears)
    num_insyears <- length(window_insyears)

    set.seed(experiment$seed)
    cl <- parallel::makeCluster(no_cores)
    doParallel::registerDoParallel(cl, cores = no_cores)
    parallel::clusterExport(cl, varlist = c("code_dir"), envir = environment())
    parallel::clusterEvalQ(cl, {
        source(file.path(code_dir, "Function.R"))
        NULL
    })
    worker_runtime_exports <- unique(c(names(global_items), names(runtime_items)))
    parallel::clusterExport(cl, varlist = worker_runtime_exports, envir = .GlobalEnv)

    save_run_snapshot <- function(file, env = parent.frame()) {
        snapshot_names <- c(
            "experiment", "model_spec", "output_paths", "log_state",
            "years", "window_insyears", "num_insyears",
            "candidate", "name_yields", "model_name", "num_regimes",
            "RData_path", "RegimeOutput_path",
            "ETreelist", "Eparalist", "oos_pred_y", "ins_pred_y", "ins_pred_y_onetree",
            "ins_year", "train_year", "new_insdata", "this_treelist",
            "split_diagnostics", "split_diag_flat", "hat.paras",
            "y", "ins_result", "para_list", "regime_output_result",
            "revised_yields", "Onetree_ins_residual", "yields_char"
        )
        snapshot_names <- intersect(snapshot_names, ls(envir = env, all.names = TRUE))
        save(list = snapshot_names, file = file, envir = env)
    }

    on.exit({
        try(doParallel::stopImplicitCluster(), silent = TRUE)
        try(parallel::stopCluster(cl), silent = TRUE)
    }, add = TRUE)

    ETreelist <- list()
    Eparalist <- list()
    oos_pred_y <- c()
    ins_pred_y <- c()
    ins_pred_y_onetree <- c()

    for (i in seq_len(num_insyears)) {
        if (i == num_insyears) {
            set.seed(experiment$seed + i)
            assign("split_seed_base", as.integer(experiment$seed + i * 100000L), envir = .GlobalEnv)
            parallel::clusterExport(cl, varlist = c("split_seed_base"), envir = .GlobalEnv)
            ins_year <- window_insyears[i]
            train_year <- years[years <= ins_year]
            print(paste0("The last ins year: ", ins_year))

            data_ins <- yields_char[which(yields_char$year %in% train_year), , drop = FALSE]
            data_tree_window <- SplitTree(data_ins, char_log, ins_year)

            new_insdata <- data_tree_window$newdata
            this_treelist <- data_tree_window$tree
            split_diagnostics <- data_tree_window$split_diagnostics
            ETreelist[[as.character(ins_year)]] <- this_treelist

            hat.paras <- data_tree_window$paras
            save(hat.paras, file = paste0(RData_path, "paras_MCMCsample.RData"))
            saveRDS(split_diagnostics, file = paste0(RData_path, "split_diagnostics_", ins_year, ".rds"))
            split_diag_flat <- dplyr::bind_rows(lapply(split_diagnostics, function(x) {
                if (length(x$diagnostics_all) == 0) {
                    return(data.frame())
                }
                this_df <- dplyr::bind_rows(lapply(x$diagnostics_all, as.data.frame))
                this_df$split_order <- x$split_order
                this_df
            }))
            if (nrow(split_diag_flat) > 0) {
                write.csv(split_diag_flat, paste0(RData_path, "split_diagnostics_", ins_year, ".csv"), row.names = FALSE)
            }
            save_run_snapshot(file = paste0(RData_path, model_name, "_", num_regimes, "_MCMCsample_onetree.RData"))

            y <- new_insdata[, name_yields]
            ins_result <- IdentiParameter(new_insdata, hat.paras, y, i, num_insyears)
            para_list <- ins_result$para_list
            Eparalist[[as.character(ins_year)]] <- para_list

            regime_output_result <- SaveRegimeOutputs(
                data = new_insdata,
                treelist = this_treelist,
                para_list = para_list,
                output_dir = RegimeOutput_path,
                file_prefix = paste0("regime_outputs_", ins_year),
                digits = 4
            )
            print(paste0("regime workbook written: ", regime_output_result$workbook_written))
            print(paste0("regime workbook path: ", regime_output_result$workbook_path))
            print(paste0("regime tex path: ", regime_output_result$tex_path))

            ins_pred_y_onetree <- ins_result$fitted_y_onetree
            print(paste0("ins year ", ins_year, " done: ", Sys.time()))
        }
    }

    doParallel::stopImplicitCluster()
    parallel::stopCluster(cl)

    save_run_snapshot(file = paste0(RData_path, model_name, "_", num_regimes, "_MCMCsample_onetree.RData"))
    write.csv(ins_pred_y_onetree, paste0(RData_path, "Onetree_ins_pred_yield_macro.csv"))
    revised_yields <- yields_char[which(yields_char$year %in% years), name_yields]
    Onetree_ins_residual <- ResSummary(revised_yields, ins_pred_y_onetree)
    write.csv(round(Onetree_ins_residual, 2), paste0(RData_path, "Onetree_ins_residual_summary.csv"))
    save_run_snapshot(file = paste0(RData_path, model_name, "_", num_regimes, "_MCMCsample_onetree.RData"))

    list(
        experiment = experiment,
        model_spec = model_spec,
        output_paths = output_paths
    )
}
