.default_outcome_sd_subject <- 0.75
.default_adherence_sd_subject <- 1.0
NULL

# Define global variables for R CMD check
utils::globalVariables(c(
    "PatientID",
    "Adherence",
    "Age",
    "GenderMale",
    "DiseaseSeverity",
    "ComorbidityIndex",
    "VisitNumber",
    "Compliant",
    "Outcome",
    "Comp_num",
    "p_marg",
    "Estimate",
    "StdError",
    "Term",
    "Method",
    "Truth",
    "Bias",
    "Treatment",
    "ps_glm",
    "ps_baseline",
    "ps_gbm",
    "ps_xgb",
    "ps_rf",
    "ps_twang",
    "all_of",
    "AvgAdherence",
    "Level",
    "Term_clean",
    "usage",
    "N_Reps",
    "True_Effect",
    "Mean_Estimate",
    "Variance",
    "RMSE",
    "Coverage",
    "bin",
    "Compliant_num",
    "mean_pred",
    "observed_rate",
    "Usage",
    "Variable",
    "PS",
    "ESS",
    "SMD",
    "Lower_Bound",
    "Upper_Bound",
    "Covered",
    ":=",
    "gender",
    "SeverityScore",
    "FunctionScore",
    "TakingAdherence",
    "Response",
    "Treatment_Arm",
    "adherence_intercept",
    "age",
    "fold",
    "id",
    "adherence_trial",
    "rho_uv",
    "visit_month",
    "ps_glm_w",
    "ps_baseline_w",
    "ps_gbm_w",
    "ps_xgb_w",
    "ps_rf_w",
    "ps_twang_w",
    "crit",
    "truth",
    ".pred_0",
    ".pred_1"
))

#' Validate a variable map structure
#' @param var_map list of variable mappings
#' @return The var_map (invisible) or stops with error
#' @export
validate_var_map <- function(var_map) {
    required <- c(
        "id",
        "adherence",
        "treatment",
        "outcome",
        "visit",
        "compliant",
        "matching_features",
        "repeated_features"
    )
    missing <- setdiff(required, names(var_map))
    if (length(missing) > 0) {
        stop(
            "var_map is missing required fields: ",
            paste(missing, collapse = ", "),
            ". See ?default_var_map."
        )
    }
    for (f in c(
        "id",
        "adherence",
        "treatment",
        "outcome",
        "visit",
        "compliant"
    )) {
        if (!is.character(var_map[[f]]) || length(var_map[[f]]) != 1) {
            stop(sprintf("var_map$%s must be a single character string.", f))
        }
    }
    for (f in c("matching_features", "repeated_features")) {
        if (is.null(var_map[[f]])) {
            var_map[[f]] <- character(0)
        } else if (!is.character(var_map[[f]])) {
            stop(sprintf(
                "var_map$%s must be a character vector (possibly empty).",
                f
            ))
        }
    }
    invisible(var_map)
}

#' Create or retrieve a variable map for the pipeline
#'
#' This function creates a list mapping standardized pipeline concepts
#' (e.g. \code{"treatment"}, \code{"outcome"}) to the specific column names
#' present in your dataset.
#'
#' \strong{Note on defaults:} The default \code{matching_features} and
#' \code{repeated_features} are common clinical trial covariate names.
#' When applying this package to an
#' \emph{external} dataset you should almost always supply your own covariate
#' lists explicitly, or use \code{\link{empty_var_map}} and fill in only the
#' columns that exist in your data.  Absent columns are silently dropped at
#' modelling time, which can lead to under-adjustment without a visible error.
#'
#' @param id character, name of the patient identifier column.
#' @param adherence character, name of the adherence/compliance column (expected to be numeric 0-1, or binary factor).
#' @param treatment character, name of the treatment assignment column (expected to be a factor).
#' @param outcome character, name of the outcome column (expected to be numeric for continuous, or binary 0/1).
#' @param visit character, name of the visit/time indicator column.
#' @param compliant character, name of the compliance/completer indicator column.
#' @param matching_features character vector, names of baseline covariates (constant per patient) to use in propensity score models.
#' @param repeated_features character vector, names of time-varying covariates (can change per visit) to include in observation-level models.
#'
#' @return A named list containing the variable mappings required by core functions.
#' @seealso \code{\link{empty_var_map}} for an empty-features variant suited to external datasets.
#' @export
default_var_map <- function(
    id = "PatientID",
    adherence = "Adherence",
    treatment = "Treatment",
    outcome = "Outcome",
    visit = "VisitNumber",
    compliant = "Compliant",
    matching_features = c(
        "Age",
        "GenderRef",
        "DiseaseSeverity",
        "ComorbidityIndex"
    ),
    repeated_features = c("ConcurrentMedication", "SymptomScore")
) {
    all_names <- unlist(c(
        id,
        adherence,
        treatment,
        outcome,
        visit,
        compliant,
        matching_features,
        repeated_features
    ))
    invalid <- all_names[all_names != make.names(all_names)]
    if (length(invalid) > 0) {
        stop(
            "The following column name(s) are not syntactically valid R names and will break model formulas: ",
            paste(invalid, collapse = ", "),
            ". Use make.names() to sanitize, or rename in source data."
        )
    }
    list(
        id = id,
        adherence = adherence,
        treatment = treatment,
        outcome = outcome,
        visit = visit,
        compliant = compliant,
        matching_features = matching_features,
        repeated_features = repeated_features
    )
}

#' Create an empty-features variable map for external datasets
#'
#' A convenience wrapper around \code{\link{default_var_map}} that sets
#' \code{matching_features} and \code{repeated_features} to \code{character(0)}.
#' Use this as a starting point when working with an external dataset and
#' supply your own covariate names explicitly to avoid accidental under-adjustment.
#'
#' @inheritParams default_var_map
#'
#' @return A named list with the same structure as \code{\link{default_var_map}}
#'   but with empty covariate vectors.
#' @seealso \code{\link{default_var_map}}
#' @examples
#' vm <- empty_var_map(
#'   id = "patient_id", adherence = "adh_rate", treatment = "arm",
#'   outcome = "egfr_change", visit = "month", compliant = "is_compliant",
#'   matching_features = c("age", "sex", "baseline_egfr"),
#'   repeated_features = c("concurrent_med")
#' )
#' @export
empty_var_map <- function(
    id = "PatientID",
    adherence = "Adherence",
    treatment = "Treatment",
    outcome = "Outcome",
    visit = "VisitNumber",
    compliant = "Compliant",
    matching_features = character(0),
    repeated_features = character(0)
) {
    default_var_map(
        id = id,
        adherence = adherence,
        treatment = treatment,
        outcome = outcome,
        visit = visit,
        compliant = compliant,
        matching_features = matching_features,
        repeated_features = repeated_features
    )
}


#' Programmatically generate parameter grid
#'
#' @param rho_range numeric vector
#' @param adherence_intercept_range numeric vector
#' @param other_params list
#'
#' @return A list of named parameter lists, one per scenario
#' @export
generate_params_grid <- function(
    rho_range,
    adherence_intercept_range,
    other_params
) {
    if (any(rho_range < -1 | rho_range > 1)) {
        stop("rho_range values must be between -1 and 1.")
    }
    grid <- expand.grid(
        rho_uv = rho_range,
        adherence_intercept = adherence_intercept_range,
        stringsAsFactors = FALSE
    )

    # Guard: Ensure elements in other_params are scalars (length 1)
    invalid_params <- names(other_params)[
        vapply(other_params, length, integer(1)) > 1
    ]
    if (length(invalid_params) > 0) {
        stop(
            "All elements in other_params must be scalars (length 1). Invalid: ",
            paste(invalid_params, collapse = ", ")
        )
    }

    lapply(seq_len(nrow(grid)), function(i) {
        row_params <- as.list(grid[i, , drop = FALSE])
        row_params <- lapply(row_params, function(x) {
            if (is.factor(x)) as.character(x) else x
        })
        c(row_params, other_params)
    })
}

#' Get Parameter List for a Specific Scenario
#'
#' @param params_grid list of param-lists (from generate_params_grid) or legacy wide data frame
#' @param row_index integer row/scenario index
#' @return A named list of parameters for the specified scenario
#' @export
get_scenario_params <- function(params_grid, row_index) {
    # Handle new list-of-lists format
    if (is.list(params_grid) && !is.data.frame(params_grid)) {
        if (row_index < 1 || row_index > length(params_grid)) {
            stop("row_index out of bounds.")
        }
        return(params_grid[[row_index]])
    }
    # Legacy wide data-frame format
    if (row_index < 1 || row_index > nrow(params_grid)) {
        stop("row_index out of bounds.")
    }
    p_row <- params_grid[row_index, ]
    p_list <- as.list(p_row)
    p_list <- lapply(p_list, function(x) {
        if (is.factor(x)) as.character(x) else x
    })
    return(p_list)
}


#' Verify realized correlation between adherence and outcome random effects
#'
#' @param p list of parameters
#' @param n integer, number of subjects. Pass the actual study n (e.g., p$num_patients)
#'   for a realistic assessment; the default of 1000 is generic.
#' @param seed integer seed for reproducible correlation checks
#' @return A list of class \code{mlpscore_rho_check} containing the empirical
#'   correlation (\code{cor}), simulated subject-level random effects
#'   (\code{simulated_effects}), the covariance matrix used (\code{sigma}), and
#'   the input \code{n} and \code{seed}.
#' @export
verify_rho_uv <- function(p, n = 1000, seed = 12345) {
    if (!is.list(p)) {
        stop("p must be a list of parameters.")
    }
    if (!is.null(p$rho_uv)) {
        rho <- as.numeric(p$rho_uv)
        if (is.na(rho) || rho < -1 || rho > 1) {
            stop("p$rho_uv must be in [-1, 1].")
        }
    }
    n <- as.integer(n)
    if (is.na(n) || n < 2) {
        stop("n must be an integer >= 2.")
    }

    sd_u <- as.numeric(p$outcome_sd_subject %||% .default_outcome_sd_subject)
    sd_v <- as.numeric(p$adherence_sd_subject %||% 1.0)
    rho_uv <- as.numeric(p$rho_uv %||% 0.4)
    Sigma <- matrix(
        c(
            sd_v^2,
            rho_uv * sd_u * sd_v,
            rho_uv * sd_u * sd_v,
            sd_u^2
        ),
        nrow = 2
    )
    uv <- withr::with_seed(
        seed,
        MASS::mvrnorm(n = n, mu = c(0, 0), Sigma = Sigma, empirical = FALSE)
    )
    out <- list(
        cor = stats::cor(uv[, 1], uv[, 2]),
        simulated_effects = uv,
        sigma = Sigma,
        n = n,
        seed = seed
    )
    class(out) <- "mlpscore_rho_check"
    out
}

#' Print method for mlpscore_rho_check
#' @param x object of class mlpscore_rho_check
#' @param ... unused
#' @keywords internal
#' @export
print.mlpscore_rho_check <- function(x, ...) {
    cat("MLPScore rho_uv verification\n")
    cat("----------------------------\n")
    cat(sprintf(
        "Target rho:    %.4f\n",
        x$sigma[1, 2] / sqrt(x$sigma[1, 1] * x$sigma[2, 2])
    ))
    cat(sprintf("Realized rho:  %.4f (n=%d, seed=%d)\n", x$cor, x$n, x$seed))
    cat(sprintf(
        "SD adherence:  %.4f (target %.4f)\n",
        sd(x$simulated_effects[, 1]),
        sqrt(x$sigma[1, 1])
    ))
    cat(sprintf(
        "SD outcome:    %.4f (target %.4f)\n",
        sd(x$simulated_effects[, 2]),
        sqrt(x$sigma[2, 2])
    ))
    invisible(x)
}

#' Estimand Choice Helper
#'
#' Returns the estimand type chosen for PS-weighted models.
#' See inst/ESTIMAND.md for the decision memo.
#' Can be overridden via options: options(MLPScore.estimand = "ITT").
#'
#' @return character string, either "ITT" or "completer"
#' @export
estimand_choice <- function() {
    getOption("MLPScore.estimand", "completer")
}

# Private helpers for input validation, column pattern matching, and coercion

validate_input <- function(x, name, expected_class, null_ok = FALSE) {
    if (null_ok && is.null(x)) {
        return(invisible(NULL))
    }
    is_match <- FALSE
    for (cls in expected_class) {
        if (cls == "numeric" && is.numeric(x)) {
            is_match <- TRUE
        } else if (cls == "logical" && is.logical(x)) {
            is_match <- TRUE
        } else if (cls == "character" && is.character(x)) {
            is_match <- TRUE
        } else if (cls == "integer" && is.integer(x)) {
            is_match <- TRUE
        } else if (inherits(x, cls)) {
            is_match <- TRUE
        }
    }
    if (!is_match) {
        stop(sprintf(
            "'%s' must be %s, got %s",
            name,
            paste(expected_class, collapse = " or "),
            class(x)[1]
        ))
    }
    invisible(x)
}

# Visits that define patient-level adherence: every visit except the first,
# which is treated as baseline, unless there is only one visit.
default_compliance_visits <- function(visits) {
    all_v <- sort(unique(visits))
    if (length(all_v) > 1) all_v[-1] else all_v
}

# Mean adherence per patient over the compliance window. The weights and the
# PP_pt population both use this, so they always agree on who is adherent.
# `compliance_visits = NULL` averages every row.
summarize_patient_adherence <- function(
    data,
    var_map,
    compliance_visits = NULL
) {
    adh <- safe_numeric(data[[var_map$adherence]])
    ids <- data[[var_map$id]]
    if (!is.null(compliance_visits)) {
        in_window <- data[[var_map$visit]] %in% compliance_visits
        adh <- adh[in_window]
        ids <- ids[in_window]
    }
    tibble::tibble(.id = ids, .adh = adh) %>%
        dplyr::group_by(.data$.id) %>%
        dplyr::summarize(
            AvgAdherence = mean(.data$.adh, na.rm = TRUE),
            .groups = "drop"
        ) %>%
        dplyr::mutate(
            AvgAdherence = dplyr::if_else(
                is.nan(.data$AvgAdherence),
                NA_real_,
                .data$AvgAdherence
            )
        ) %>%
        dplyr::rename(!!rlang::sym(var_map$id) := ".id")
}

# 0/1 indicator for the second treatment level, the arm whose probability the
# treatment propensity score models.
treatment_indicator <- function(x) {
    x <- factor(x)
    as.numeric(x == levels(x)[2])
}

get_weight_cols <- function(df) {
    if (is.null(df)) {
        return(character(0))
    }
    grep("^w_", names(df), value = TRUE)
}

get_ps_cols <- function(df) {
    if (is.null(df)) {
        return(character(0))
    }
    grep("^ps_", names(df), value = TRUE)
}

safe_numeric <- function(x, warn = FALSE) {
    if (is.null(x)) {
        return(NULL)
    }
    result <- suppressWarnings(as.numeric(as.character(x)))
    if (warn && any(is.na(result) & !is.na(x))) {
        n_failed <- sum(is.na(result) & !is.na(x))
        warning(sprintf("%d values failed numeric coercion", n_failed))
    }
    result
}
