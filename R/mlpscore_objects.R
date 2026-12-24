#' Propensity-score control settings
#'
#' @param n_folds Integer number of outer cross-fitting folds.
#' @param ps_clip_bounds Numeric length-2 vector used to clip propensity scores
#'   inside weight calculations.
#' @param low_threshold Numeric lower bound used by positivity diagnostics.
#' @param high_threshold Numeric upper bound used by positivity diagnostics.
#' @param trees Named list with optional entries \code{xgb}, \code{rf},
#'   \code{gbm}, and \code{twang}.
#' @param xgb_cv_rounds Integer number of rounds used for inner XGBoost CV.
#' @param test_mode Logical override for package test mode. If \code{NULL},
#'   package options/environment defaults are used.
#' @param known_allocation Numeric scalar or vector of marginal allocation
#'   probabilities used when \code{ps_target = "treatment"} and the true
#'   allocation is known (e.g., from a randomised trial). When a scalar is
#'   supplied it is recycled to all rows; when a vector it must match the number
#'   of rows in the data. Values must be strictly between 0 and 1. When
#'   \code{NULL} (default), the marginal probability is estimated from the data.
#' @param tune_rf Logical; if \code{TRUE}, the random-forest \code{min_n}
#'   hyperparameter is selected via \code{tune::tune_grid()} and
#'   \code{yardstick::roc_auc} on an inner 3-fold CV of the full training data
#'   before cross-fitting begins.  The candidate grid is
#'   \code{c(2, 5, 10, 20)} (or \code{c(2, 5)} in test mode).
#'   Requires the \pkg{tune} and \pkg{yardstick} packages.
#'   Defaults to \code{FALSE}.
#'
#' @param oracle_vars Optional character vector or formula terms for fitting an
#'   oracle GLM comparator model with true non-linear or interaction terms.
#'   When \code{NULL} (default), no oracle GLM is fit.
#'
#' @return A list of class \code{mlpscore_control}.
#' @export
ps_control <- function(
    n_folds = 5,
    ps_clip_bounds = c(0.01, 0.99),
    low_threshold = 0.05,
    high_threshold = 0.95,
    trees = list(),
    xgb_cv_rounds = NULL,
    test_mode = NULL,
    known_allocation = NULL,
    tune_rf = FALSE,
    oracle_vars = NULL
) {
    if (
        !is.numeric(n_folds) ||
            length(n_folds) != 1 ||
            is.na(n_folds) ||
            n_folds <= 1
    ) {
        rlang::abort(
            "ps_control() requires n_folds to be an integer greater than 1."
        )
    }
    if (
        !is.numeric(ps_clip_bounds) ||
            length(ps_clip_bounds) != 2 ||
            any(is.na(ps_clip_bounds)) ||
            ps_clip_bounds[1] <= 0 ||
            ps_clip_bounds[2] >= 1 ||
            ps_clip_bounds[1] >= ps_clip_bounds[2]
    ) {
        rlang::abort(
            "ps_control() requires ps_clip_bounds to satisfy 0 < lower < upper < 1."
        )
    }
    if (
        !is.numeric(low_threshold) ||
            !is.numeric(high_threshold) ||
            length(low_threshold) != 1 ||
            length(high_threshold) != 1 ||
            is.na(low_threshold) ||
            is.na(high_threshold) ||
            low_threshold <= 0 ||
            high_threshold >= 1 ||
            low_threshold >= high_threshold
    ) {
        rlang::abort(
            "ps_control() requires low_threshold and high_threshold to satisfy 0 < low < high < 1."
        )
    }
    if (!is.list(trees)) {
        rlang::abort("ps_control() requires trees to be a named list.")
    }
    if (
        !is.null(xgb_cv_rounds) &&
            (!is.numeric(xgb_cv_rounds) ||
                length(xgb_cv_rounds) != 1 ||
                is.na(xgb_cv_rounds) ||
                xgb_cv_rounds <= 0)
    ) {
        rlang::abort(
            "ps_control() requires xgb_cv_rounds to be a positive integer when supplied."
        )
    }
    if (
        !is.null(test_mode) &&
            (!is.logical(test_mode) ||
                length(test_mode) != 1 ||
                is.na(test_mode))
    ) {
        rlang::abort(
            "ps_control() requires test_mode to be TRUE, FALSE, or NULL."
        )
    }
    if (!is.null(known_allocation)) {
        if (
            !is.numeric(known_allocation) ||
                any(is.na(known_allocation)) ||
                any(known_allocation <= 0) ||
                any(known_allocation >= 1)
        ) {
            rlang::abort(
                "ps_control() requires known_allocation to be numeric between 0 and 1 exclusive."
            )
        }
    }
    if (!is.logical(tune_rf) || length(tune_rf) != 1 || is.na(tune_rf)) {
        rlang::abort("ps_control() requires tune_rf to be TRUE or FALSE.")
    }
    if (isTRUE(tune_rf)) {
        if (!requireNamespace("tune", quietly = TRUE)) {
            rlang::abort(
                "ps_control(tune_rf = TRUE) requires the 'tune' package. Install it with: install.packages('tune')"
            )
        }
        if (!requireNamespace("yardstick", quietly = TRUE)) {
            rlang::abort(
                "ps_control(tune_rf = TRUE) requires the 'yardstick' package. Install it with: install.packages('yardstick')"
            )
        }
    }

    control <- list(
        n_folds = as.integer(n_folds),
        ps_clip_bounds = as.numeric(ps_clip_bounds),
        low_threshold = as.numeric(low_threshold),
        high_threshold = as.numeric(high_threshold),
        trees = trees,
        xgb_cv_rounds = if (is.null(xgb_cv_rounds)) {
            NULL
        } else {
            as.integer(xgb_cv_rounds)
        },
        test_mode = test_mode,
        known_allocation = known_allocation,
        tune_rf = isTRUE(tune_rf),
        oracle_vars = oracle_vars
    )
    class(control) <- c("mlpscore_control", "list")
    control
}

is_mlpscore_test_mode <- function() {
    isTRUE(getOption("MLPScore.test_mode", FALSE)) ||
        identical(Sys.getenv("MLPSCORE_TEST_MODE"), "true")
}

resolve_ps_target <- function(ps_target) {
    ps_target <- match.arg(ps_target, c("compliance", "completer", "treatment"))
    if (identical(ps_target, "completer")) {
        rlang::warn(c(
            "ps_target = 'completer' is a legacy alias.",
            i = "Using canonical value 'compliance', which models selection into adherence rather than a principal-stratum effect."
        ))
        return("compliance")
    }
    ps_target
}

describe_estimand <- function(level, ps_target) {
    ps_target <- resolve_ps_target(ps_target)
    if (identical(ps_target, "treatment")) {
        return("treatment IPTW estimand")
    }
    if (identical(level, "obs")) {
        return("per-visit adherent contrast (legacy PP_obs)")
    }
    "adherent-patient contrast (legacy PP_pt)"
}

describe_population_label <- function(level) {
    if (identical(level, "obs")) {
        "Per-visit adherent subset (legacy PP_obs)"
    } else {
        "Adherent-patient subset (legacy PP_pt)"
    }
}

resolve_ps_control <- function(
    control = NULL,
    n_folds = NULL,
    ps_clip_bounds = NULL,
    low_threshold = NULL,
    high_threshold = NULL,
    trees_xgb = NULL,
    trees_rf = NULL,
    trees_gbm = NULL,
    nrounds_cv = NULL,
    trees_twang = NULL,
    is_test_mode = NULL,
    known_allocation = NULL,
    oracle_vars = NULL
) {
    defaults <- ps_control()
    if (is.null(control)) {
        control <- defaults
    } else {
        if (!inherits(control, "mlpscore_control")) {
            rlang::abort("control must be created by ps_control().")
        }
        control <- utils::modifyList(defaults, control)
        class(control) <- class(defaults)
    }

    tree_overrides <- list(
        xgb = trees_xgb,
        rf = trees_rf,
        gbm = trees_gbm,
        twang = trees_twang
    )
    for (nm in names(tree_overrides)) {
        val <- tree_overrides[[nm]]
        if (!is.null(val)) {
            val <- suppressWarnings(as.integer(val))
            if (is.na(val) || length(val) != 1 || val <= 0) {
                rlang::abort(sprintf(
                    "%s must be a positive integer.",
                    paste0("trees_", nm)
                ))
            }
            control$trees[[nm]] <- val
        }
    }

    if (!is.null(n_folds)) {
        control$n_folds <- as.integer(n_folds)
    }
    if (!is.null(ps_clip_bounds)) {
        control$ps_clip_bounds <- as.numeric(ps_clip_bounds)
    }
    if (!is.null(low_threshold)) {
        control$low_threshold <- as.numeric(low_threshold)
    }
    if (!is.null(high_threshold)) {
        control$high_threshold <- as.numeric(high_threshold)
    }
    if (!is.null(nrounds_cv)) {
        control$xgb_cv_rounds <- as.integer(nrounds_cv)
    }
    if (!is.null(oracle_vars)) {
        control$oracle_vars <- oracle_vars
    }
    if (!is.null(known_allocation)) {
        if (
            !is.numeric(known_allocation) ||
                any(is.na(known_allocation)) ||
                any(known_allocation <= 0) ||
                any(known_allocation >= 1)
        ) {
            rlang::abort(
                "known_allocation must be numeric between 0 and 1 exclusive."
            )
        }
        control$known_allocation <- known_allocation
    }

    test_mode_flag <- if (!is.null(is_test_mode)) {
        isTRUE(is_test_mode)
    } else if (!is.null(control$test_mode)) {
        isTRUE(control$test_mode)
    } else {
        is_mlpscore_test_mode()
    }
    control$test_mode <- test_mode_flag

    base_tree_defaults <- if (test_mode_flag) {
        list(xgb = 2L, rf = 5L, gbm = 10L, twang = 5L, xgb_cv_rounds = 5L)
    } else {
        list(
            xgb = 200L,
            rf = 1000L,
            gbm = 500L,
            twang = 3000L,
            xgb_cv_rounds = 200L
        )
    }

    for (nm in c("xgb", "rf", "gbm", "twang")) {
        val <- control$trees[[nm]] %||% base_tree_defaults[[nm]]
        val <- suppressWarnings(as.integer(val))
        if (is.na(val) || val <= 0) {
            rlang::abort(sprintf(
                "control$trees[['%s']] must be a positive integer.",
                nm
            ))
        }
        control$trees[[nm]] <- val
    }

    control$xgb_cv_rounds <- suppressWarnings(as.integer(
        control$xgb_cv_rounds %||% base_tree_defaults$xgb_cv_rounds
    ))
    if (is.na(control$xgb_cv_rounds) || control$xgb_cv_rounds <= 0) {
        rlang::abort("control$xgb_cv_rounds must be a positive integer.")
    }

    # Preserve tune_rf flag from the supplied control object; default to FALSE
    if (is.null(control$tune_rf)) {
        control$tune_rf <- FALSE
    }

    class(control) <- c("mlpscore_control", "list")
    control
}

#' Construct an mlpscore_result Object
#'
#' @param x data frame
#' @param outcome_type character
#' @param weighting_level character
#' @param ps_target character
#' @param estimand_label character
#' @param var_map list
#' @param control mlpscore_control
#' @param degenerate_compliance logical
#' @param true_effects numeric or NULL
#' @param positivity_check list or NULL
#' @param clipping_info list or NULL
#' @param tuning_info list or NULL
#' @param trim_info list or NULL
#' @param compliance_threshold numeric or NULL
#' @param source_call call or NULL
#' @param compliance_visits visits used for patient-level adherence, or NULL
#' @return An `mlpscore_result` object
#' @export
new_mlpscore_result <- function(
    x,
    outcome_type,
    weighting_level,
    ps_target,
    estimand_label,
    var_map,
    control,
    degenerate_compliance = FALSE,
    true_effects = NULL,
    positivity_check = NULL,
    clipping_info = NULL,
    tuning_info = NULL,
    trim_info = NULL,
    compliance_threshold = NULL,
    source_call = NULL,
    compliance_visits = NULL
) {
    x <- as.data.frame(x)
    attr(x, "outcome_type") <- outcome_type
    attr(x, "weighting_level") <- weighting_level
    attr(x, "ps_target") <- ps_target
    attr(x, "estimand_label") <- estimand_label
    attr(x, "var_map") <- var_map
    attr(x, "ps_control") <- control
    attr(x, "degenerate_compliance") <- isTRUE(degenerate_compliance)
    attr(x, "true_effects") <- true_effects
    attr(x, "positivity_check") <- positivity_check
    attr(x, "clipping_info") <- clipping_info
    attr(x, "tuning_info") <- tuning_info
    attr(x, "trim_info") <- trim_info
    attr(x, "compliance_threshold") <- compliance_threshold
    attr(x, "source_call") <- source_call
    attr(x, "compliance_visits") <- compliance_visits
    class(x) <- unique(c("mlpscore_result", class(x)))
    validate_mlpscore_result(x)
    x
}

validate_mlpscore_result <- function(x) {
    required_attrs <- c(
        "outcome_type",
        "weighting_level",
        "ps_target",
        "estimand_label",
        "var_map",
        "ps_control",
        "degenerate_compliance"
    )
    missing_attrs <- required_attrs[vapply(
        required_attrs,
        function(a) is.null(attr(x, a)),
        logical(1)
    )]
    if (length(missing_attrs) > 0) {
        rlang::abort(paste(
            "mlpscore_result is missing required attributes:",
            paste(missing_attrs, collapse = ", ")
        ))
    }
    if (
        !identical(attr(x, "weighting_level"), "pt") &&
            !identical(attr(x, "weighting_level"), "obs")
    ) {
        rlang::abort(
            "mlpscore_result requires weighting_level to be 'pt' or 'obs'."
        )
    }
    invisible(x)
}

#' Construct an mlpscore_summary Object
#'
#' @param x data frame
#' @param metadata list
#' @return An `mlpscore_summary` object
#' @export
new_mlpscore_summary <- function(x, metadata = list()) {
    x <- tibble::as_tibble(x)
    for (nm in names(metadata)) {
        attr(x, nm) <- metadata[[nm]]
    }
    class(x) <- unique(c("mlpscore_summary", class(x)))
    validate_mlpscore_summary(x)
    x
}

validate_mlpscore_summary <- function(x) {
    required_cols <- c(
        "Method",
        "Term",
        "Estimate",
        "StdError",
        "Level",
        "Population",
        "Estimand",
        "VarianceMethod"
    )
    missing_cols <- setdiff(required_cols, names(x))
    if (length(missing_cols) > 0) {
        rlang::abort(paste(
            "mlpscore_summary is missing required columns:",
            paste(missing_cols, collapse = ", ")
        ))
    }
    invisible(x)
}

strip_mlpscore_derived_cols <- function(data) {
    drop_cols <- c(
        grep("^ps_", names(data), value = TRUE),
        grep("^w_", names(data), value = TRUE),
        grep("^\\.\\.?mlpscore_", names(data), value = TRUE),
        "p_marg",
        ".co_fold"
    )
    data[, setdiff(names(data), unique(drop_cols)), drop = FALSE]
}

mlpscore_furrr_options <- function(seed = TRUE, chunk_size = NULL) {
    if (!is.null(chunk_size)) {
        furrr::furrr_options(
            seed = seed,
            scheduling = 1,
            chunk_size = chunk_size
        )
    } else {
        furrr::furrr_options(seed = seed, scheduling = 1)
    }
}

validate_parallel_workers <- function(parallel) {
    if (isTRUE(parallel) && future::nbrOfWorkers() < 2) {
        rlang::abort(c(
            "parallel = TRUE requires a non-sequential future plan with at least 2 workers.",
            i = "On Windows, call future::plan(future::multisession, workers = 2) before running simulation sweeps."
        ))
    }
    invisible(TRUE)
}
