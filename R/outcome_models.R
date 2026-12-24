#' Extract Comparison Populations for Analysis
#'
#' Subsets the data into ITT, Per-Protocol Patient-level (PP_pt), and
#' Per-Protocol Observation-level (PP_obs) comparison populations.
#'
#' @param weighted_data Augmented data frame from \code{estimate_ps_and_weights}.
#' @param threshold_pt Numeric compliance threshold for PP_pt (default 0.8).
#' @param threshold_obs Numeric compliance threshold for PP_obs (default 0.8).
#' @param compliance_visits Optional numeric vector of visits used for PP_pt compliance check.
#'   If not supplied, uses the visits recorded by \code{estimate_ps_and_weights}
#'   or, failing that, all visits except the baseline/first visit.
#' @param obs_compliance_visits Optional numeric vector of visits used for PP_obs compliance check.
#'   If not supplied, uses all visits in the data.
#' @param renormalize_weights Logical; if \code{TRUE} (default), re-normalizes PS weights within PP populations.
#' @param var_map Named list mapping variable names (defaults to \code{default_var_map()}).
#' @details
#' \strong{Estimand & Weighting Assumptions:}
#' \itemize{
#'   \item \code{PP_obs} weighting is cross-sectional/per-visit and \emph{not} cumulative IPCW (Inverse Probability of Censoring Weighting). The weights adjust for selection into compliance at each visit on its own margin, but do not accumulate compliance histories across visits. This estimates a specific per-visit per-protocol estimand under the assumption of no unmeasured time-varying confounding.
#'   \item Standard errors computed for weighted models (e.g. via \code{survey::svyglm} or GEE) treat the propensity score weights as fixed/known. This standard simplification assumes correct model specification and may understate uncertainty in small samples if the models are misspecified.
#' }
#'
#' @return A list containing three data frames: \code{ITT}, \code{PP_pt}, and \code{PP_obs}.
#' @export
get_comparison_populations <- function(
    weighted_data,
    threshold_pt = 0.8,
    threshold_obs = 0.8,
    compliance_visits = NULL,
    obs_compliance_visits = NULL,
    renormalize_weights = TRUE,
    var_map = default_var_map()
) {
    validate_input(weighted_data, "weighted_data", "data.frame")
    validate_input(threshold_pt, "threshold_pt", "numeric")
    validate_input(threshold_obs, "threshold_obs", "numeric")
    validate_input(renormalize_weights, "renormalize_weights", "logical")
    rlang::inform(
        c(
            "PP_obs is the package's per-visit adherent subset.",
            i = paste0(
                "Weighting is cross-sectional (per-visit), not cumulative IPCW. ",
                "See ?get_comparison_populations for estimand details."
            )
        ),
        .frequency = "once",
        .frequency_id = "mlpscore_ppobs_inform"
    )
    var_map <- validate_var_map(var_map)
    if (is.null(weighted_data) || nrow(weighted_data) == 0) {
        res_list <- list(
            ITT = weighted_data,
            PP_pt = weighted_data,
            PP_obs = weighted_data
        )
        class(res_list) <- c("mlpscore_population", class(res_list))
        return(res_list)
    }

    threshold_pt <- as.numeric(threshold_pt)
    threshold_obs <- as.numeric(threshold_obs)
    if (is.na(threshold_pt) || threshold_pt <= 0 || threshold_pt > 1) {
        stop("threshold_pt must be in (0, 1].")
    }
    if (is.na(threshold_obs) || threshold_obs <= 0 || threshold_obs > 1) {
        stop("threshold_obs must be in (0, 1].")
    }

    # Task 20: Add estimand caveat attribute for PP_obs
    # Set default compliance visits for patient level: all visits except baseline/visit 1
    if (is.null(compliance_visits)) {
        compliance_visits <- attr(weighted_data, "compliance_visits") %||%
            default_compliance_visits(weighted_data[[var_map$visit]])
    }

    pop_itt <- weighted_data
    all_pt_ids <- unique(weighted_data[[var_map$id]])
    pt_in_window <- unique(weighted_data[[var_map$id]][
        weighted_data[[var_map$visit]] %in% compliance_visits
    ])
    excluded <- setdiff(all_pt_ids, pt_in_window)
    if (length(excluded) > 0) {
        warning(sprintf(
            "PP_pt: %d of %d patients have no visits in compliance_visits=%s; excluded.",
            length(excluded),
            length(all_pt_ids),
            paste(compliance_visits, collapse = ",")
        ))
    }

    # PP_pt: Compliant patients (average adherence across compliance window >= threshold)
    adh_vals_pt <- safe_numeric(
        weighted_data[[var_map$adherence]],
        warn = FALSE
    )
    if (all(is.na(adh_vals_pt))) {
        stop(
            "adherence column '",
            var_map$adherence,
            "' is entirely NA after coercion to numeric."
        )
    }
    pt_adherence <- summarize_patient_adherence(
        weighted_data,
        var_map,
        compliance_visits
    ) %>%
        dplyr::mutate(
            IsPtCompliant = !is.na(AvgAdherence) &
                (AvgAdherence >= threshold_pt)
        )
    n_na_adherence <- sum(is.na(pt_adherence$AvgAdherence))
    if (n_na_adherence > 0) {
        warning(sprintf(
            "PP_pt: %d patients have all-NA adherence in the compliance window and are excluded.",
            n_na_adherence
        ))
    }
    compliant_patients <- pt_adherence[[var_map$id]][which(
        pt_adherence$IsPtCompliant
    )]
    pop_pp_pt <- weighted_data %>%
        dplyr::filter(!!rlang::sym(var_map$id) %in% compliant_patients) %>%
        dplyr::select(
            -dplyr::any_of(c(
                ".mlpscore_adh_num",
                "..mlpscore_adh_num",
                ".adh_num_internal"
            ))
        )

    if (is.null(obs_compliance_visits)) {
        obs_compliance_visits <- unique(weighted_data[[var_map$visit]])
    }
    adh_vals_obs <- safe_numeric(
        weighted_data[[var_map$adherence]],
        warn = FALSE
    )
    if (all(is.na(adh_vals_obs))) {
        stop(
            "adherence column '",
            var_map$adherence,
            "' is entirely NA after coercion to numeric."
        )
    }
    weighted_data_obs <- weighted_data
    weighted_data_obs$.adh_num_internal <- adh_vals_obs
    pop_pp_obs <- weighted_data_obs %>%
        dplyr::filter(
            !!rlang::sym(var_map$visit) %in% obs_compliance_visits
        ) %>%
        dplyr::filter(
            !is.na(.data$.adh_num_internal) &
                .data$.adh_num_internal >= threshold_obs
        ) %>%
        dplyr::select(-dplyr::any_of(".adh_num_internal"))

    warn_if_weights_mismatch(
        weighted_data,
        var_map,
        adherent = if (
            identical(attr(weighted_data, "weighting_level"), "pt")
        ) {
            weighted_data[[var_map$id]] %in% compliant_patients
        } else {
            !is.na(adh_vals_obs) & adh_vals_obs >= threshold_obs
        }
    )

    renorm <- function(df) {
        if (is.null(df) || nrow(df) == 0) {
            return(df)
        }
        w_cols <- get_weight_cols(df)
        for (w in w_cols) {
            m <- mean(df[[w]], na.rm = TRUE)
            if (is.finite(m) && m > 0) df[[w]] <- df[[w]] / m
        }
        df
    }
    if (renormalize_weights) {
        pop_pp_pt <- renorm(pop_pp_pt)
        pop_pp_obs <- renorm(pop_pp_obs)
        attr(pop_pp_obs, "estimand_caveat") <- paste0(
            "PS weights were estimated on the full ITT data and re-normalized ",
            "to mean 1 within PP_obs. Interpretation: a re-weighted per-protocol ",
            "estimand under the assumption that PS is correctly specified. Note: ",
            "PP_obs weighting is cross-sectional (per-visit) and not cumulative IPCW."
        )
    } else {
        attr(pop_pp_obs, "estimand_caveat") <- paste0(
            "WARNING: PS weights estimated on full data; applied unmodified to ",
            "PP_obs subset. Weight mean is no longer 1; estimates and SEs are biased. ",
            "Note: PP_obs weighting is cross-sectional (per-visit) and not cumulative IPCW."
        )
        # Emit a visible warning so callers who lose the attribute (e.g. via
        # dplyr operations) still see this critical methodological caveat.
        rlang::warn(c(
            "renormalize_weights = FALSE: PS weights were estimated on the full ITT data and are applied",
            "unmodified to the PP_obs subset.  The weight mean is no longer 1; downstream",
            "estimates and standard errors will be biased.",
            i = "Set renormalize_weights = TRUE (the default) to re-normalize weights to mean 1 within PP populations."
        ))
    }

    res_list <- list(ITT = pop_itt, PP_pt = pop_pp_pt, PP_obs = pop_pp_obs)
    for (name in names(res_list)) {
        attr(res_list[[name]], "outcome_type") <- attr(
            weighted_data,
            "outcome_type"
        )
        attr(res_list[[name]], "true_effects") <- attr(
            weighted_data,
            "true_effects"
        )
        attr(res_list[[name]], "weighting_level") <- attr(
            weighted_data,
            "weighting_level"
        )
        attr(res_list[[name]], "positivity_check") <- attr(
            weighted_data,
            "positivity_check"
        )
        attr(res_list[[name]], "degenerate_compliance") <- attr(
            weighted_data,
            "degenerate_compliance"
        )
        attr(res_list[[name]], "var_map") <- var_map
        attr(res_list[[name]], "ps_target") <- attr(weighted_data, "ps_target")
        attr(res_list[[name]], "estimand_label") <- attr(
            weighted_data,
            "estimand_label"
        )
        attr(res_list[[name]], "population_label") <- switch(
            name,
            ITT = "Intent-to-treat cohort",
            PP_pt = describe_population_label("pt"),
            PP_obs = describe_population_label("obs")
        )
    }

    class(res_list) <- c("mlpscore_population", class(res_list))
    res_list
}

# Adherence weights only suit the population whose membership they model. Warn
# when the per-protocol population uses another threshold or visit window.
warn_if_weights_mismatch <- function(weighted_data, var_map, adherent) {
    if (
        is.null(attr(weighted_data, "compliance_threshold")) ||
            !identical(attr(weighted_data, "ps_target"), "compliance") ||
            !(var_map$compliant %in% names(weighted_data))
    ) {
        return(invisible(NULL))
    }
    modelled <- as.character(weighted_data[[var_map$compliant]]) == "1"
    n_diff <- sum(modelled != adherent, na.rm = TRUE)
    if (n_diff > 0) {
        rlang::warn(
            c(
                sprintf(
                    "The weights and the per-protocol population disagree on adherence for %d of %d rows.",
                    n_diff,
                    nrow(weighted_data)
                ),
                i = paste0(
                    "Use the same adherence threshold and visits in estimate_ps_and_weights() and ",
                    "get_comparison_populations(). For visit-level weights, '",
                    var_map$compliant,
                    "' should be 1 exactly when adherence is at or above the threshold."
                )
            ),
            class = "mlpscore_warning_adherence_mismatch"
        )
    }
    invisible(NULL)
}

# AIPW needs the probability of treatment. Scores for adherence look the same
# (numbers between 0 and 1) but give a biased estimate.
check_aipw_ps_target <- function(ps_target) {
    if (identical(ps_target, "compliance")) {
        rlang::abort(
            c(
                "AIPW needs treatment propensity scores.",
                x = "These scores were estimated with ps_target = \"compliance\", so they are the probability of adherence.",
                i = "Re-run estimate_ps_and_weights() with ps_target = \"treatment\" (two arms only), or set estimate_aipw = FALSE."
            ),
            class = "mlpscore_error_aipw_ps_target",
            call = NULL
        )
    }
    invisible(NULL)
}

#' Fit Outcome Model
#'
#' Fits a weighted or unweighted outcome model using mixed-effects (lmer/glmer),
#' standard regression (lm/glm), or survey-weighted regression (svyglm).
#'
#' @param data A data frame containing the variables.
#' @param formula_rhs Character string representing the right-hand side of the formula.
#' @param var_map Named list mapping variable names.
#' @param is_binary Logical indicating whether the outcome is binary.
#' @param weight_col Optional character string specifying the weights column.
#' @param corstr Optional character string specifying the correlation structure for GEE models.
#'
#' @return A fitted model object, or NULL if fitting fails.
#' @export
fit_outcome_model <- function(
    data,
    formula_rhs,
    var_map,
    is_binary,
    weight_col = NULL,
    corstr = NULL
) {
    validate_input(data, "data", "data.frame")
    if (
        is.null(formula_rhs) ||
            !is.character(formula_rhs) ||
            length(formula_rhs) != 1 ||
            trimws(formula_rhs) == ""
    ) {
        stop("'formula_rhs' must be a non-empty character string.")
    }
    var_map <- validate_var_map(var_map)
    validate_input(is_binary, "is_binary", "logical")
    validate_input(weight_col, "weight_col", "character", null_ok = TRUE)
    validate_input(corstr, "corstr", "character", null_ok = TRUE)

    if (!is.null(weight_col)) {
        formula_str <- paste(var_map$outcome, "~", formula_rhs)
        design <- survey::svydesign(
            ids = as.formula(paste("~", var_map$id)),
            weights = as.formula(paste("~", weight_col)),
            data = data
        )
        family <- if (is_binary) {
            stats::binomial(link = "logit")
        } else {
            stats::gaussian()
        }
        model <- tryCatch(
            survey::svyglm(
                as.formula(formula_str),
                design = design,
                family = family
            ),
            error = function(e) {
                warning(
                    "survey::svyglm failed for ",
                    weight_col,
                    ": ",
                    e$message
                )
                NULL
            }
        )
        if (!is.null(model) && any(is.na(coef(model)))) {
            warning(sprintf(
                "Model '%s' has %d NA coefficients (rank deficiency). Likely cause: collinear or constant covariates.",
                formula_str,
                sum(is.na(coef(model)))
            ))
        }
        return(model)
    }

    has_re <- var_map$id %in%
        names(data) &&
        length(unique(data[[var_map$id]])) < nrow(data) &&
        length(unique(data[[var_map$id]])) > 1
    if (has_re) {
        # GEE requires data to be sorted by cluster ID to have contiguous rows
        data <- data[order(data[[var_map$id]]), ]
        formula_str <- paste(
            var_map$outcome,
            "~",
            formula_rhs,
            "+ (1 |",
            var_map$id,
            ")"
        )
        func <- if (is_binary) lme4::glmer else lme4::lmer
        args <- list(formula = as.formula(formula_str), data = data)
        if (is_binary) {
            args$family <- stats::binomial
            args$control <- lme4::glmerControl(optCtrl = list(maxfun = 1000))
        } else {
            args$control <- lme4::lmerControl(optCtrl = list(maxfun = 1000))
        }

        # Collect all lme4 warnings (convergence, singular fit, etc.) so they are
        # re-raised as warnings after the model is returned, rather than being
        # silently swallowed or – worse – converted into errors that trigger the
        # GEE fallback unnecessarily. Only a genuine *error* from lme4 should
        # initiate the fallback chain.
        lme4_warnings <- character(0)
        model <- tryCatch(
            {
                withCallingHandlers(
                    do.call(func, args),
                    warning = function(w) {
                        lme4_warnings <<- c(lme4_warnings, conditionMessage(w))
                        invokeRestart("muffleWarning")
                    }
                )
            },
            error = function(e) {
                warning(sprintf(
                    "Mixed model failed (%s); falling back to GEE. ",
                    conditionMessage(e)
                ))
                formula_str_fix <- paste(var_map$outcome, "~", formula_rhs)
                family <- if (is_binary) {
                    stats::binomial(link = "logit")
                } else {
                    stats::gaussian()
                }

                # Determine default based on visit spacing if NULL
                if (is.null(corstr)) {
                    if (var_map$visit %in% names(data)) {
                        v_vals <- unique(stats::na.omit(data[[var_map$visit]]))
                        if (length(v_vals) > 2) {
                            v_diffs <- diff(sort(v_vals))
                            if (length(unique(v_diffs)) == 1) {
                                corstr_val <- "ar1"
                            } else {
                                corstr_val <- "exchangeable"
                            }
                        } else {
                            corstr_val <- "exchangeable"
                        }
                    } else {
                        corstr_val <- "exchangeable"
                    }
                } else {
                    corstr_val <- match.arg(
                        corstr,
                        c("exchangeable", "independence", "ar1")
                    )
                }

                gee_model <- tryCatch(
                    {
                        geepack::geeglm(
                            as.formula(formula_str_fix),
                            data = data,
                            id = data[[var_map$id]],
                            family = family,
                            corstr = corstr_val
                        )
                    },
                    error = function(err) {
                        warning(sprintf(
                            "GEE fallback failed (%s); falling back to fixed-effects. ",
                            conditionMessage(err)
                        ))
                        func_fix <- if (is_binary) stats::glm else stats::lm
                        args_fix <- list(
                            formula = as.formula(formula_str_fix),
                            data = data
                        )
                        if (is_binary) {
                            args_fix$family <- stats::binomial
                        }
                        do.call(func_fix, args_fix)
                    }
                )
                gee_model
            }
        )
        # Re-raise any collected lme4 warnings after the model is returned so
        # callers can see them without causing the GEE fallback.
        if (length(lme4_warnings) > 0 && inherits(model, "merMod")) {
            rlang::warn(paste(lme4_warnings, collapse = "; "), call = NULL)
        }
    } else {
        formula_str <- paste(var_map$outcome, "~", formula_rhs)
        func <- if (is_binary) stats::glm else stats::lm
        args <- list(formula = as.formula(formula_str), data = data)
        if (is_binary) {
            args$family <- stats::binomial
        }
        model <- do.call(func, args)
    }

    if (!is.null(model)) {
        if (inherits(model, c("lm", "glm")) && any(is.na(coef(model)))) {
            actual_formula <- paste(
                deparse(formula(model), width.cutoff = 500L),
                collapse = " "
            )
            warning(sprintf(
                "Model '%s' has %d NA coefficients (rank deficiency). Likely cause: collinear or constant covariates.",
                actual_formula,
                sum(is.na(coef(model)))
            ))
        } else if (
            inherits(model, "merMod") &&
                length(attr(model@pp$X, "col.dropped")) > 0
        ) {
            actual_formula <- paste(
                deparse(formula(model), width.cutoff = 500L),
                collapse = " "
            )
            warning(sprintf(
                "Model '%s' has %d NA coefficients (rank deficiency). Likely cause: collinear or constant covariates.",
                actual_formula,
                length(attr(model@pp$X, "col.dropped"))
            ))
        }
    }
    model
}

#' Infer Outcome Type (Binary or Continuous)
#'
#' @param data data frame
#' @param var_map variable mapping list
#' @param outcome_type optional character string, "binary" or "continuous"
#' @return logical; TRUE if outcome is binary, FALSE otherwise
#' @export
infer_outcome_type <- function(data, var_map, outcome_type = NULL) {
    if (!is.null(outcome_type)) {
        return(outcome_type == "binary")
    }
    if (!is.null(attr(data, "outcome_type"))) {
        return(attr(data, "outcome_type") == "binary")
    }
    out_col <- var_map$outcome
    if (out_col %in% names(data)) {
        raw_val <- data[[out_col]]
        if (
            is.factor(raw_val) || is.character(raw_val) || is.logical(raw_val)
        ) {
            out_vals <- unique(raw_val)
            out_vals <- out_vals[!is.na(out_vals)]
            return(length(out_vals) == 2)
        }
        out_vals <- unique(raw_val)
        out_vals <- out_vals[!is.na(out_vals)]
        return(length(out_vals) == 2 && all(out_vals %in% c(0, 1)))
    }
    FALSE
}

# Get model-based standard errors (helper)
#
# @param m A fitted model object
# @return A numeric vector of standard errors
get_model_se <- function(m) {
    coefs <- summary(m)$coefficients
    se_col <- intersect(
        c("Std. Error", "Std.err", "Std.Error"),
        colnames(coefs)
    )[1]
    if (is.na(se_col)) {
        warning(
            "Could not find standard error column in coefficients table. Returning NA for standard errors."
        )
        res <- rep(NA_real_, nrow(coefs))
        names(res) <- rownames(coefs)
        return(res)
    }
    coefs[, se_col]
}

#' Extract Treatment Effect Estimates and Compare Methods
#'
#' Fits the specified outcome models across comparison populations (ITT, Per-Protocol)
#' and computes robust standard errors using sandwich estimators.
#'
#' @param weighted_data Augmented data frame from \code{estimate_ps_and_weights}.
#' @param populations List of comparison populations from \code{get_comparison_populations}.
#' @param level Character string, either "pt" (patient-level) or "obs" (observation-level).
#' @param var_map Named list mapping variable names (defaults to \code{default_var_map()}).
#' @param outcome_type character string representing type of outcome ("continuous" or "binary").
#' @param include_interaction logical, whether to include Treatment * VisitNumber interaction (default TRUE)
#' @param fallback_to_model_se logical, whether to fall back to naive standard errors if robust SE calculation fails.
#' @param estimate_aipw logical, whether to estimate AIPW. Requires scores
#'   estimated with \code{ps_target = "treatment"}. AIPW rows use the full
#'   intent-to-treat cohort and average over all visits, whatever
#'   \code{include_interaction} is.
#' @param corstr character string, correlation structure for GEE models.
#' @param ps_clip_bounds numeric vector of length 2, bounds to clip propensity scores. Defaults to \code{c(0.01, 0.99)}.
#' @param ps_inference character string. \code{"analytic"} (default) uses the
#'   fitted model's sandwich/influence-function standard errors. \code{"bootstrap"}
#'   re-estimates PS models on bootstrap resamples for PS-weighted estimators.
#' @param bootstrap_reps Integer number of bootstrap replicates when
#'   \code{ps_inference = "bootstrap"}.
#' @param bootstrap_seed Optional integer base seed for bootstrap inference.
#' @param sandwich_lme4 Logical, whether to use sandwich variance estimation for lme4 models. Defaults to FALSE.
#'
#' @return A data frame summarizing treatment effect estimates across methods
#' @examples
#' set.seed(1)
#' dat <- data.frame(
#'   PatientID = paste0("P", rep(1:10, each = 2)),
#'   VisitNumber = rep(1:2, 10),
#'   Treatment = factor(rep(c("Treatment_1", "Treatment_2"), 10)),
#'   Age = rnorm(20, 50, 10),
#'   DiseaseSeverity = runif(20, 1, 10),
#'   ComorbidityIndex = rpois(20, 1),
#'   ConcurrentMedication = rbinom(20, 1, 0.3),
#'   SymptomScore = rnorm(20, 10, 3),
#'   Adherence = runif(20, 0.4, 1),
#'   Outcome = rnorm(20, 10, 2)
#' )
#' dat$Compliant <- factor(as.integer(dat$Adherence >= 0.8), levels = c(0, 1))
#' weighted <- estimate_ps_and_weights(dat, level = "obs", seed = 3)
#' pops <- get_comparison_populations(weighted)
#' summarize_comparisons(weighted, pops, level = "obs")
#' @export
summarize_comparisons <- function(
    weighted_data,
    populations,
    level = c("pt", "obs"),
    var_map = default_var_map(),
    outcome_type = NULL,
    include_interaction = TRUE,
    fallback_to_model_se = FALSE,
    estimate_aipw = FALSE,
    corstr = NULL,
    ps_clip_bounds = c(0.01, 0.99),
    ps_inference = c("analytic", "bootstrap"),
    bootstrap_reps = 200,
    bootstrap_seed = NULL,
    sandwich_lme4 = FALSE
) {
    validate_input(weighted_data, "weighted_data", "data.frame")
    validate_input(populations, "populations", "list")
    level <- match.arg(level)
    ps_inference <- match.arg(ps_inference)
    var_map <- validate_var_map(var_map)
    validate_input(include_interaction, "include_interaction", "logical")
    validate_input(fallback_to_model_se, "fallback_to_model_se", "logical")
    validate_input(estimate_aipw, "estimate_aipw", "logical")
    validate_input(corstr, "corstr", "character", null_ok = TRUE)
    validate_input(ps_clip_bounds, "ps_clip_bounds", "numeric")
    validate_input(bootstrap_reps, "bootstrap_reps", "numeric")
    validate_input(sandwich_lme4, "sandwich_lme4", "logical")

    if (isTRUE(estimate_aipw)) {
        check_aipw_ps_target(attr(weighted_data, "ps_target"))
    }

    is_binary <- infer_outcome_type(weighted_data, var_map, outcome_type)

    if (inherits(weighted_data, "mlpscore_result")) {
        validate_mlpscore_result(weighted_data)
    }

    w_level <- attr(weighted_data, "weighting_level")
    if (is.null(w_level)) {
        warning(
            "Required metadata attribute 'weighting_level' is missing from weighted_data. Defaulting to '",
            level,
            "'."
        )
        w_level <- level
    } else if (w_level != level) {
        stop(sprintf(
            "Level passed to summarize_comparisons ('%s') does not match weighting_level in weighted_data ('%s').",
            level,
            w_level
        ))
    }

    if (isTRUE(attr(weighted_data, "degenerate_compliance"))) {
        ps_cols <- get_ps_cols(weighted_data)
        adj_methods <- paste0("PS_adj_", sub("^ps_", "", ps_cols))
        methods <- c(
            "ITT",
            "Naive_unweighted",
            "PS_glm",
            "PS_baseline",
            "PS_gbm",
            "PS_xgb",
            "PS_rf",
            "PS_twang",
            "PS_adj",
            adj_methods
        )
        if (estimate_aipw) {
            aipw_methods <- paste0("AIPW_", sub("^ps_", "", ps_cols))
            methods <- c(methods, aipw_methods)
        }
        trt_levels <- levels(factor(weighted_data[[var_map$treatment]]))
        terms <- if (length(trt_levels) > 1) trt_levels[-1] else "Treatment_2"
        grid <- expand.grid(
            Method = methods,
            Term = terms,
            stringsAsFactors = FALSE
        )
        summary_df <- data.frame(
            Method = grid$Method,
            Term = grid$Term,
            Estimate = NA_real_,
            StdError = NA_real_,
            Statistic = NA_real_,
            StatName = if (is_binary) "z-value" else "t-value",
            Level = level,
            Population = describe_population_label(level),
            Estimand = attr(weighted_data, "estimand_label") %||%
                describe_estimand(
                    level,
                    attr(weighted_data, "ps_target") %||% "compliance"
                ),
            VarianceMethod = "not-estimated",
            observed_adherence_rate = mean(
                as.numeric(as.character(weighted_data[[var_map$adherence]])),
                na.rm = TRUE
            ),
            n_itt = nrow(weighted_data),
            n_completer = NA_integer_,
            n_unique_patients_itt = length(unique(weighted_data[[var_map$id]])),
            n_unique_patients_completer = NA_integer_,
            stringsAsFactors = FALSE
        )
        message("Degenerate compliance detected; returning NA for estimates.")
        return(new_mlpscore_summary(
            summary_df,
            metadata = list(var_map = var_map)
        ))
    }

    fit_model <- function(data, weight_col = NULL, include_interaction = TRUE) {
        if (is.null(data) || nrow(data) == 0) {
            return(NULL)
        }
        if (length(unique(data[[var_map$treatment]])) < 2) {
            warning(
                "Treatment arm has less than 2 levels in the data. Cannot fit model."
            )
            return(NULL)
        }
        if (any(is.na(data[[var_map$id]]))) {
            na_rows <- sum(is.na(data[[var_map$id]]))
            model_type_str <- if (!is.null(weight_col)) {
                "weighted"
            } else {
                "unweighted"
            }
            warning(sprintf(
                "%d rows with NA patient ID removed before fitting %s model.",
                na_rows,
                model_type_str
            ))
            data <- data[!is.na(data[[var_map$id]]), ]
            if (nrow(data) == 0) return(NULL)
        }
        rhs <- var_map$treatment
        if (
            var_map$visit %in%
                names(data) &&
                length(unique(data[[var_map$visit]])) > 1
        ) {
            rhs <- if (include_interaction) {
                paste0(rhs, " * ", var_map$visit)
            } else {
                paste(rhs, "+", var_map$visit)
            }
        }
        fit_outcome_model(
            data = data,
            formula_rhs = rhs,
            var_map = var_map,
            is_binary = is_binary,
            weight_col = weight_col,
            corstr = corstr
        )
    }

    completer_pop <- if (level == "pt") {
        populations$PP_pt
    } else {
        populations$PP_obs
    }
    models <- list(
        ITT = fit_model(
            populations$ITT,
            include_interaction = include_interaction
        ),
        Naive_unweighted = fit_model(
            completer_pop,
            include_interaction = include_interaction
        )
    )
    if ("w_glm" %in% names(completer_pop)) {
        models$PS_glm <- fit_model(
            completer_pop,
            "w_glm",
            include_interaction = include_interaction
        )
    }
    if ("w_baseline" %in% names(completer_pop)) {
        models$PS_baseline <- fit_model(
            completer_pop,
            "w_baseline",
            include_interaction = include_interaction
        )
    }
    if ("w_gbm" %in% names(completer_pop)) {
        models$PS_gbm <- fit_model(
            completer_pop,
            "w_gbm",
            include_interaction = include_interaction
        )
    }
    if ("w_xgb" %in% names(completer_pop)) {
        models$PS_xgb <- fit_model(
            completer_pop,
            "w_xgb",
            include_interaction = include_interaction
        )
    }
    if ("w_rf" %in% names(completer_pop)) {
        models$PS_rf <- fit_model(
            completer_pop,
            "w_rf",
            include_interaction = include_interaction
        )
    }
    if ("w_twang" %in% names(completer_pop)) {
        models$PS_twang <- fit_model(
            completer_pop,
            "w_twang",
            include_interaction = include_interaction
        )
    }
    if ("ps_glm" %in% names(completer_pop)) {
        models$PS_adj <- fit_ps_covariate_adjustment(
            completer_pop,
            "ps_glm",
            var_map = var_map,
            outcome_type = outcome_type,
            include_interaction = include_interaction,
            corstr = corstr
        )
    }
    ps_cols <- get_ps_cols(completer_pop)
    for (ps_col in ps_cols) {
        learner_name <- sub("^ps_", "", ps_col)
        models[[paste0(
            "PS_adj_",
            learner_name
        )]] <- fit_ps_covariate_adjustment(
            completer_pop,
            ps_col,
            var_map = var_map,
            outcome_type = outcome_type,
            include_interaction = include_interaction,
            corstr = corstr
        )
    }

    names_before <- names(models)
    models <- models[!vapply(models, is.null, logical(1))]
    dropped <- setdiff(names_before, names(models))
    if (length(dropped) > 0) {
        warning(
            "The following methods returned NULL models and were dropped from results: ",
            paste(dropped, collapse = ", "),
            ". Likely cause: empty completer population."
        )
    }

    se_fallback_env <- new.env(parent = emptyenv())
    se_fallback_env$fallbacks <- list()

    get_robust_se <- function(m, data = NULL, label = "") {
        if (inherits(m, c("svyglm", "geeglm"))) {
            return(list(se = get_model_se(m), fallback = FALSE))
        }
        if (inherits(m, "merMod") && !isTRUE(sandwich_lme4)) {
            return(list(se = get_model_se(m), fallback = FALSE))
        }

        cluster_ids <- NULL
        if (inherits(m, "merMod")) {
            cluster_ids <- tryCatch(m@frame[[var_map$id]], error = function(e) {
                NULL
            })
        } else if (!is.null(data) && (var_map$id %in% names(data))) {
            cluster_ids <- data[[var_map$id]]
        }

        if (is.null(cluster_ids) || all(is.na(cluster_ids))) {
            if (isTRUE(fallback_to_model_se)) {
                warning(sprintf(
                    "Cluster IDs unavailable for robust SE computation for '%s'. Falling back to model-based standard errors.",
                    label
                ))
                return(list(se = get_model_se(m), fallback = TRUE))
            } else {
                warning(sprintf(
                    "Cluster IDs unavailable for robust SE computation for '%s'; returning NA.",
                    label
                ))
                se <- get_model_se(m)
                se[] <- NA_real_
                return(list(se = se, fallback = TRUE))
            }
        }

        # Try CR2 first
        vcov_err_cr2 <- NULL
        vcov_cr <- tryCatch(
            {
                clubSandwich::vcovCR(m, cluster = cluster_ids, type = "CR2")
            },
            error = function(e) {
                vcov_err_cr2 <<- e$message
                NULL
            }
        )
        if (!is.null(vcov_cr)) {
            return(list(se = sqrt(diag(vcov_cr)), fallback = FALSE))
        }

        # Try CR0 fallback
        vcov_err_cr0 <- NULL
        vcov_cr0 <- tryCatch(
            {
                clubSandwich::vcovCR(m, cluster = cluster_ids, type = "CR0")
            },
            error = function(e) {
                vcov_err_cr0 <<- e$message
                NULL
            }
        )
        if (!is.null(vcov_cr0)) {
            warning(sprintf(
                "Using CR0 instead of CR2 for '%s' (CR2 failed: %s)",
                label,
                vcov_err_cr2
            ))
            return(list(se = sqrt(diag(vcov_cr0)), fallback = FALSE))
        }

        # Final fallback
        if (isTRUE(fallback_to_model_se)) {
            warning(sprintf(
                "Robust SE computation failed for '%s' (CR2 failed: %s; CR0 failed: %s). Falling back to model-based standard errors.",
                label,
                vcov_err_cr2,
                vcov_err_cr0
            ))
            return(list(se = get_model_se(m), fallback = TRUE))
        } else {
            warning(sprintf(
                "Robust SE computation failed for '%s' (CR2 failed: %s; CR0 failed: %s); returning NA.",
                label,
                vcov_err_cr2,
                vcov_err_cr0
            ))
            se <- get_model_se(m)
            se[] <- NA_real_
            return(list(se = se, fallback = TRUE))
        }
    }

    extract_effects <- function(m, label) {
        if (is.null(m)) {
            return(NULL)
        }
        m_class <- class(m)[1]
        summ <- summary(m)
        coefs <- summ$coefficients
        model_data <- if (label == "ITT") populations$ITT else completer_pop
        robust_result <- get_robust_se(m, data = model_data, label = label)
        se_robust <- robust_result$se
        if (isTRUE(robust_result$fallback)) {
            se_fallback_env$fallbacks[[label]] <- TRUE
        }

        se_col <- intersect(
            c("Std. Error", "Std.err", "Std.Error"),
            colnames(coefs)
        )[1]
        if (is.na(se_col)) {
            warning(
                "Could not find standard error column in coefficients table. Returning NA for standard errors."
            )
            std_errs <- rep(NA_real_, nrow(coefs))
            names(std_errs) <- rownames(coefs)
        } else {
            std_errs <- coefs[, se_col]
        }

        common_names <- intersect(names(se_robust), rownames(coefs))
        if (length(common_names) > 0) {
            std_errs[common_names] <- se_robust[common_names]
        }

        est_col <- intersect(
            c("Estimate", "estimate", "Value"),
            colnames(coefs)
        )[1]
        if (is.na(est_col)) {
            stop("Could not find estimate column in coefficients table.")
        }
        estimates <- coefs[, est_col]

        statistics <- estimates / std_errs
        trt_levels <- if (isS4(m)) {
            NULL
        } else {
            tryCatch(m$xlevels[[var_map$treatment]], error = function(e) NULL)
        }
        if (
            is.null(trt_levels) &&
                inherits(m, "merMod") &&
                var_map$treatment %in% names(m@frame)
        ) {
            trt_levels <- levels(factor(m@frame[[var_map$treatment]]))
        }
        if (is.null(trt_levels)) {
            trt_levels <- levels(factor(model_data[[var_map$treatment]]))
        }
        term_names <- rownames(coefs)
        find_term <- function(pattern) {
            hits <- term_names[term_names == pattern]
            if (length(hits) == 1) {
                return(hits)
            }
            stripped <- gsub("`", "", term_names, fixed = TRUE)
            hits <- term_names[stripped == pattern]
            if (length(hits) == 1) hits else NULL
        }
        res_list <- list()
        for (lvl in trt_levels[-1]) {
            main_term <- paste0(var_map$treatment, lvl)
            int_term1 <- paste0(var_map$treatment, lvl, ":", var_map$visit)
            int_term2 <- paste0(var_map$visit, ":", var_map$treatment, lvl)
            matched_term <- if (
                include_interaction &&
                    (var_map$visit %in% colnames(model_data)) &&
                    length(unique(model_data[[var_map$visit]])) > 1
            ) {
                find_term(int_term1) %||%
                    find_term(int_term2) %||%
                    find_term(main_term)
            } else {
                find_term(main_term)
            }
            if (!is.null(matched_term)) {
                idx <- which(term_names == matched_term)
                est <- estimates[idx]
                se <- std_errs[idx]
                if (is.na(est) || is.na(se)) {
                    warning(sprintf(
                        "Method '%s', Term '%s': NA estimate or SE (rank deficiency).",
                        label,
                        lvl
                    ))
                    next
                }
                stat_name <- if ("t value" %in% colnames(coefs)) {
                    "t-value"
                } else if ("z value" %in% colnames(coefs)) {
                    "z-value"
                } else if (is_binary) {
                    "z-value"
                } else {
                    "t-value"
                }
                res_list[[lvl]] <- data.frame(
                    Method = label,
                    Term = lvl,
                    Estimate = est,
                    StdError = se,
                    Statistic = statistics[idx],
                    StatName = stat_name,
                    ModelClass = m_class,
                    stringsAsFactors = FALSE
                )
            }
        }
        if (length(res_list) == 0) {
            return(NULL)
        }
        do.call(rbind, res_list)
    }

    weighted_estimand <- attr(weighted_data, "estimand_label") %||%
        describe_estimand(
            level,
            attr(weighted_data, "ps_target") %||% "compliance"
        )
    weighted_population <- attr(completer_pop, "population_label") %||%
        describe_population_label(level)

    attach_method_rate <- function(label, df, weighted_data, completer_pop) {
        if (is.null(df)) {
            return(NULL)
        }
        if (label == "ITT") {
            rate <- mean(
                as.numeric(as.character(weighted_data[[var_map$adherence]])),
                na.rm = TRUE
            )
            population_label <- "Intent-to-treat cohort"
            estimand_label <- "intent-to-treat contrast"
            variance_method <- if (nrow(df) == 0) {
                "model"
            } else if (df$ModelClass[1] %in% c("svyglm", "geeglm")) {
                "sandwich"
            } else {
                "cluster-robust/model"
            }
        } else if (
            label %in%
                c("Naive_unweighted", "PS_adj", "PS_cov_adj") ||
                startsWith(label, "PS_adj_")
        ) {
            rate <- if (is.null(completer_pop) || nrow(completer_pop) == 0) {
                NA_real_
            } else {
                mean(
                    as.numeric(as.character(completer_pop[[
                        var_map$adherence
                    ]])),
                    na.rm = TRUE
                )
            }
            population_label <- weighted_population
            estimand_label <- weighted_estimand
            variance_method <- if (startsWith(label, "PS_adj")) {
                "cluster-robust/model"
            } else {
                "model"
            }
        } else if (startsWith(label, "PS_")) {
            w_col <- paste0("w_", sub("PS_", "", label))
            if (w_col %in% names(completer_pop) && nrow(completer_pop) > 0) {
                w <- completer_pop[[w_col]]
                adh <- as.numeric(as.character(completer_pop[[
                    var_map$adherence
                ]]))
                denom <- sum(w[!is.na(adh)], na.rm = TRUE)
                rate <- if (is.finite(denom) && denom > 0) {
                    sum(w * adh, na.rm = TRUE) / denom
                } else {
                    NA_real_
                }
            } else {
                rate <- NA_real_
            }
            population_label <- weighted_population
            estimand_label <- weighted_estimand
            variance_method <- "survey sandwich"
        } else {
            rate <- mean(
                as.numeric(as.character(weighted_data[[var_map$adherence]])),
                na.rm = TRUE
            )
            population_label <- weighted_population
            estimand_label <- weighted_estimand
            variance_method <- "model"
        }
        df$observed_adherence_rate <- rate
        df$Population <- population_label
        df$Estimand <- estimand_label
        df$VarianceMethod <- variance_method
        df
    }

    summary_df <- purrr::map2_dfr(models, names(models), function(m, nm) {
        attach_method_rate(
            nm,
            extract_effects(m, nm),
            weighted_data,
            completer_pop
        )
    })

    # AIPW integration
    if (isTRUE(estimate_aipw)) {
        ps_cols <- get_ps_cols(weighted_data)
        for (ps_col in ps_cols) {
            method_label <- paste0("AIPW_", sub("^ps_", "", ps_col))
            aipw_res <- tryCatch(
                {
                    cluster_col <- var_map$id
                    df_val <- NULL
                    if (
                        !is.null(cluster_col) &&
                            (cluster_col %in% names(weighted_data))
                    ) {
                        df_val <- max(
                            1,
                            length(unique(weighted_data[[cluster_col]])) - 2
                        )
                    } else {
                        df_val <- max(1, nrow(weighted_data) - 2)
                    }
                    fit_aipw(
                        weighted_data,
                        ps_col = ps_col,
                        var_map = var_map,
                        ps_clip_bounds = ps_clip_bounds,
                        df = df_val
                    )
                },
                error = function(e) {
                    warning(sprintf(
                        "AIPW fitting failed for '%s': %s",
                        ps_col,
                        conditionMessage(e)
                    ))
                    NULL
                }
            )
            if (!is.null(aipw_res)) {
                trt_levels <- levels(factor(weighted_data[[var_map$treatment]]))
                term_name <- if (length(trt_levels) > 1) {
                    trt_levels[2]
                } else {
                    "Treatment_2"
                }
                stat_val <- if (!is.na(aipw_res$se) && aipw_res$se > 0) {
                    aipw_res$estimate / aipw_res$se
                } else {
                    NA_real_
                }
                stat_name <- if (is_binary) "z-value" else "t-value"

                outcome_m_class <- if (!is.null(aipw_res$outcome_model)) {
                    class(aipw_res$outcome_model)[1]
                } else {
                    "AIPW"
                }
                aipw_row <- data.frame(
                    Method = method_label,
                    Term = term_name,
                    Estimate = aipw_res$estimate,
                    StdError = aipw_res$se,
                    Statistic = stat_val,
                    StatName = stat_name,
                    Population = "Intent-to-treat cohort",
                    Estimand = "average treatment effect (AIPW)",
                    VarianceMethod = "cross-fit EIF",
                    observed_adherence_rate = mean(
                        as.numeric(as.character(weighted_data[[
                            var_map$adherence
                        ]])),
                        na.rm = TRUE
                    ),
                    ModelClass = outcome_m_class,
                    stringsAsFactors = FALSE
                )
                summary_df <- rbind(summary_df, aipw_row)
            }
        }
    }

    se_fallbacks <- se_fallback_env$fallbacks
    if (length(se_fallbacks) > 0) {
        if (fallback_to_model_se) {
            warning(sprintf(
                "Robust SE computation failed or cluster IDs missing for %d method(s): %s. Standard errors fell back to model-based (naive).",
                length(se_fallbacks),
                paste(unique(names(se_fallbacks)), collapse = ", ")
            ))
        } else {
            warning(sprintf(
                "Robust SE computation failed or cluster IDs missing for %d method(s): %s. Standard errors are NA.",
                length(se_fallbacks),
                paste(unique(names(se_fallbacks)), collapse = ", ")
            ))
        }
    }
    if (nrow(summary_df) == 0) {
        return(new_mlpscore_summary(
            data.frame(
                Method = character(),
                Term = character(),
                Estimate = numeric(),
                StdError = numeric(),
                Statistic = numeric(),
                StatName = character(),
                Level = character(),
                Population = character(),
                Estimand = character(),
                VarianceMethod = character(),
                observed_adherence_rate = numeric(),
                n_itt = integer(),
                n_completer = integer(),
                n_unique_patients_itt = integer(),
                n_unique_patients_completer = integer(),
                stringsAsFactors = FALSE
            ),
            metadata = list(var_map = var_map)
        ))
    }
    summary_df$Level <- level
    summary_df$n_itt <- nrow(populations$ITT)
    summary_df$n_completer <- nrow(completer_pop)
    summary_df$n_unique_patients_itt <- length(unique(populations$ITT[[
        var_map$id
    ]]))
    summary_df$n_unique_patients_completer <- length(unique(completer_pop[[
        var_map$id
    ]]))

    if (identical(ps_inference, "bootstrap")) {
        bootstrap_df <- bootstrap_ps_weighted_inference(
            weighted_data = weighted_data,
            level = level,
            var_map = var_map,
            include_interaction = include_interaction,
            corstr = corstr,
            bootstrap_reps = as.integer(bootstrap_reps),
            bootstrap_seed = bootstrap_seed,
            estimate_aipw = estimate_aipw,
            ps_clip_bounds = ps_clip_bounds
        )
        if (!is.null(bootstrap_df) && nrow(bootstrap_df) > 0) {
            summary_df <- dplyr::left_join(
                summary_df,
                bootstrap_df,
                by = c("Method", "Term")
            )
            boot_idx <- !is.na(summary_df$BootstrapSE)
            summary_df$StdError[boot_idx] <- summary_df$BootstrapSE[boot_idx]
            summary_df$VarianceMethod[boot_idx] <- summary_df$BootstrapVariance[
                boot_idx
            ]
            summary_df$Statistic[boot_idx] <- summary_df$Estimate[boot_idx] /
                summary_df$StdError[boot_idx]
            summary_df$BootstrapSE <- NULL
            summary_df$BootstrapVariance <- NULL
        }
    }

    new_mlpscore_summary(
        summary_df,
        metadata = list(var_map = var_map, estimand = weighted_estimand)
    )
}

build_covariate_rhs <- function(
    var_map,
    data,
    include_interaction,
    ps_col = NULL
) {
    covars <- intersect(var_map$matching_features, names(data))
    visit_present <- var_map$visit %in%
        names(data) &&
        length(unique(data[[var_map$visit]])) > 1
    if (visit_present) {
        covars <- c(covars, var_map$visit)
    }
    if (!is.null(var_map$repeated_features)) {
        active_repeated <- intersect(var_map$repeated_features, names(data))
        if (length(active_repeated) > 0) {
            covars <- c(covars, active_repeated)
        }
    }

    if (is.null(ps_col)) {
        if (include_interaction && visit_present) {
            rhs <- paste0(
                var_map$treatment,
                " * ",
                var_map$visit,
                " + ",
                paste(setdiff(covars, var_map$visit), collapse = " + ")
            )
        } else {
            rhs_vars <- c(var_map$treatment, covars)
            rhs <- paste(rhs_vars, collapse = " + ")
        }
    } else {
        centered_ps_col <- paste0(ps_col, "_centered")
        if (include_interaction && visit_present) {
            other_covars <- setdiff(
                c(centered_ps_col, setdiff(covars, var_map$visit)),
                var_map$visit
            )
            rhs <- paste0(
                var_map$treatment,
                " * ",
                var_map$visit,
                " + ",
                centered_ps_col,
                " * ",
                var_map$treatment,
                " + ",
                paste(setdiff(other_covars, centered_ps_col), collapse = " + ")
            )
        } else {
            rhs_vars <- c(var_map$treatment, centered_ps_col, covars)
            rhs <- paste(rhs_vars, collapse = " + ")
            rhs <- paste0(rhs, " + ", centered_ps_col, " * ", var_map$treatment)
        }
    }
    rhs
}

#' Regression Adjustment with Propensity Score as Covariate
#'
#' This function implements a regression-based adjustment strategy by including
#' the estimated propensity score as an additional covariate in the outcome
#' regression model.
#'
#' \strong{This is NOT doubly-robust AIPW.}  Including the PS as a covariate
#' provides bias reduction only when the outcome model is correctly specified;
#' it does not provide the double-robustness property of the augmented
#' inverse-probability weighting estimator.  For a doubly-robust estimator
#' (consistent when either the PS \emph{or} outcome model is correct) use
#' \code{\link{fit_aipw}} instead.  Results from this function appear under
#' \code{PS_adj_*} labels in the summary to make the distinction visible.
#'
#' @param data data frame with PS and outcomes
#' @param ps_col column name of propensity score
#' @param var_map list, a mapping of database columns
#' @param outcome_type character string representing type of outcome ("continuous" or "binary").
#' @param include_interaction logical, whether to include Treatment * VisitNumber interaction (default TRUE)
#' @param corstr character string representing correlation structure for GEE models
#' @seealso \code{\link{fit_aipw}} for the doubly-robust augmented IPW estimator.
#' @export
fit_ps_covariate_adjustment <- function(
    data,
    ps_col,
    var_map = default_var_map(),
    outcome_type = NULL,
    include_interaction = TRUE,
    corstr = NULL
) {
    var_map <- validate_var_map(var_map)
    if (is.null(data) || nrow(data) == 0) {
        return(NULL)
    }
    if (length(unique(data[[var_map$treatment]])) < 2) {
        warning(
            "Treatment arm has less than 2 levels in the data. Cannot fit PS covariate adjustment model."
        )
        return(NULL)
    }

    # Determine outcome type
    is_binary <- infer_outcome_type(data, var_map, outcome_type)

    # Check if ps_col is practically constant (degenerate) to avoid collinearity hangs in mixed models
    is_constant <- FALSE
    if (length(unique(data[[ps_col]])) < 2) {
        is_constant <- TRUE
    } else {
        ps_sd <- stats::sd(data[[ps_col]], na.rm = TRUE)
        if (is.na(ps_sd) || ps_sd < 0.05) {
            is_constant <- TRUE
        }
    }

    if (is_constant) {
        rhs <- build_covariate_rhs(
            var_map,
            data,
            include_interaction,
            ps_col = NULL
        )
        return(fit_outcome_model(
            data = data,
            formula_rhs = rhs,
            var_map = var_map,
            is_binary = is_binary,
            corstr = corstr
        ))
    }

    # Center propensity score before building interaction so the main Treatment effect is interpretable at the average PS
    centered_ps_col <- paste0(ps_col, "_centered")
    data[[centered_ps_col]] <- data[[ps_col]] -
        mean(data[[ps_col]], na.rm = TRUE)

    rhs <- build_covariate_rhs(
        var_map,
        data,
        include_interaction,
        ps_col = ps_col
    )
    fit_outcome_model(
        data = data,
        formula_rhs = rhs,
        var_map = var_map,
        is_binary = is_binary,
        corstr = corstr
    )
}

#' Run Per-Protocol Analysis at Multiple Adherence Cutoffs
#'
#' Automates the full propensity-score pipeline (PS estimation, population
#' extraction, and outcome comparison) across a vector of adherence cutoffs.
#' For each cutoff, the \code{Compliant} indicator is recomputed, propensity
#' scores are re-estimated, and results are returned as a named list.
#'
#' This runs all analyses for multiple adherence thresholds
#' (e.g., 0.70, 0.80, and 0.90) in a single function call.
#'
#' @param dat data frame with longitudinal data (compatible with
#'   \code{estimate_ps_and_weights}).
#' @param cutoffs numeric vector of adherence cutoffs (between 0 and 1) to sweep.
#'   Defaults to \code{c(0.7, 0.8, 0.9)}.
#' @param level character, \code{"pt"} (patient-level, default) or \code{"obs"}
#'   (observation-level).
#' @param var_map list, variable mapping (defaults to \code{default_var_map()}).
#' @param ps_target character, \code{"compliance"} (default; legacy alias
#'   \code{"completer"}) to model propensity for entering the adherence-defined
#'   analysis subset, or \code{"treatment"} for standard treatment PS.
#'   See \code{\link{estimate_ps_and_weights}}.
#' @param control Control settings created by \code{\link{ps_control}}.
#' @param seed integer seed for reproducibility. Defaults to 12345.
#' @param include_interaction logical, whether to include a Treatment-by-visit
#'   interaction in outcome models. Defaults to FALSE.
#' @param adjust_multiplicity logical, whether to perform Holm-Bonferroni p-value
#'   adjustment for multiplicity across cutoffs and estimators. Defaults to FALSE.
#' @param adjust_method character, method for multiplicity adjustment (passed to
#'   \code{p.adjust}). Defaults to \code{"holm"}.
#' @param estimate_aipw logical, whether to estimate AIPW. Requires
#'   \code{ps_target = "treatment"}. Defaults to FALSE.
#' @param corstr character, optional correlation structure for GEE models.
#' @param ps_inference character string passed to
#'   \code{\link{summarize_comparisons}}.
#' @param bootstrap_reps Integer number of bootstrap replicates when
#'   \code{ps_inference = "bootstrap"}.
#' @param bootstrap_seed Optional bootstrap seed passed to
#'   \code{\link{summarize_comparisons}}.
#'
#' @return A named list with one entry per cutoff (names are \code{"cutoff_0.7"},
#'   \code{"cutoff_0.8"}, etc.). Each entry is itself a list with:
#'   \describe{
#'     \item{cutoff}{The adherence cutoff value used.}
#'     \item{weighted_data}{Augmented data frame with PS and weights.}
#'     \item{populations}{Comparison populations (ITT, PP_pt, PP_obs).}
#'     \item{results}{Outcome comparison results data frame.}
#'   }
#' @examples
#' \dontrun{
#' # Requires pslongSim for simulation data generation
#' # sim_data <- pslongSim::generate_longitudinal_data(...)
#' pp_results <- run_per_protocol_analysis(sim_data, cutoffs = c(0.7, 0.8, 0.9))
#' lapply(pp_results, function(x) x$results[, c("Method", "Term", "Estimate")])
#' }
#' @param ps_clip_bounds numeric vector of length 2, bounds to clip propensity scores. Defaults to \code{c(0.01, 0.99)}.
#' @param adjust_methods character vector of Method names to include in the multiplicity family. If \code{NULL} (default), all calculated methods are adjusted.
#' @param sandwich_lme4 Logical, whether to use sandwich variance estimation for lme4 models. Defaults to FALSE.
#'
#' @details When \code{adjust_multiplicity = TRUE}, the family of hypotheses adjusted for multiplicity via \code{adjust_method} spans all combinations of cutoffs, terms, and estimators by default (or the subset specified in \code{adjust_methods}). Note that since these estimators are highly correlated (using overlapping data and methods), the adjustment may be conservative.
#'
#' \strong{Methodological Caveat:} PP_obs weighting in this package is cross-sectional/per-visit, not cumulative-IPCW. It corrects for the current visit's selection into compliance on its own margin, but does not accumulate compliance histories across visits.
#' @export
run_per_protocol_analysis <- function(
    dat,
    cutoffs = c(0.7, 0.8, 0.9),
    level = c("pt", "obs"),
    var_map = default_var_map(),
    ps_target = c("compliance", "completer", "treatment"),
    control = NULL,
    seed = 12345,
    include_interaction = FALSE,
    adjust_multiplicity = FALSE,
    adjust_method = "holm",
    estimate_aipw = FALSE,
    corstr = NULL,
    ps_clip_bounds = c(0.01, 0.99),
    adjust_methods = NULL,
    ps_inference = c("analytic", "bootstrap"),
    bootstrap_reps = 200,
    bootstrap_seed = NULL,
    sandwich_lme4 = FALSE
) {
    level <- match.arg(level)
    ps_target <- resolve_ps_target(ps_target)
    ps_inference <- match.arg(ps_inference)
    var_map <- validate_var_map(var_map)
    control <- resolve_ps_control(
        control = control,
        ps_clip_bounds = ps_clip_bounds
    )
    if (isTRUE(estimate_aipw)) {
        check_aipw_ps_target(ps_target)
    }

    if (
        !is.numeric(cutoffs) ||
            length(cutoffs) == 0 ||
            any(is.na(cutoffs)) ||
            any(cutoffs <= 0) ||
            any(cutoffs >= 1)
    ) {
        stop(
            "cutoffs must be a non-empty numeric vector with all values strictly between 0 and 1."
        )
    }
    cutoffs <- sort(unique(cutoffs))

    results_list <- lapply(cutoffs, function(cutoff) {
        dat_cut <- dat
        if (!(var_map$adherence %in% names(dat_cut))) {
            stop(sprintf(
                "Column '%s' (var_map$adherence) not found in dat.",
                var_map$adherence
            ))
        }
        adh_num <- safe_numeric(dat_cut[[var_map$adherence]], warn = FALSE)
        dat_cut[[var_map$compliant]] <- factor(
            ifelse(!is.na(adh_num) & adh_num >= cutoff, 1, 0),
            levels = c(0, 1)
        )

        weighted <- tryCatch(
            estimate_ps_and_weights(
                dat_cut,
                level = level,
                var_map = var_map,
                compliance_threshold = cutoff,
                seed = seed,
                ps_target = ps_target,
                control = control
            ),
            error = function(e) {
                warning(sprintf(
                    "estimate_ps_and_weights failed for cutoff=%.2f: %s",
                    cutoff,
                    conditionMessage(e)
                ))
                NULL
            }
        )
        if (is.null(weighted)) {
            return(list(
                cutoff = cutoff,
                weighted_data = NULL,
                populations = NULL,
                results = NULL
            ))
        }
        populations <- tryCatch(
            get_comparison_populations(
                weighted,
                threshold_pt = cutoff,
                threshold_obs = cutoff,
                var_map = var_map
            ),
            error = function(e) {
                warning(sprintf(
                    "get_comparison_populations failed for cutoff=%.2f: %s",
                    cutoff,
                    conditionMessage(e)
                ))
                NULL
            }
        )
        if (is.null(populations)) {
            return(list(
                cutoff = cutoff,
                weighted_data = weighted,
                populations = NULL,
                results = NULL
            ))
        }
        comparisons <- tryCatch(
            summarize_comparisons(
                weighted,
                populations,
                level = level,
                var_map = var_map,
                include_interaction = include_interaction,
                estimate_aipw = estimate_aipw,
                corstr = corstr,
                ps_clip_bounds = control$ps_clip_bounds,
                ps_inference = ps_inference,
                bootstrap_reps = bootstrap_reps,
                bootstrap_seed = bootstrap_seed,
                sandwich_lme4 = sandwich_lme4
            ),
            error = function(e) {
                warning(sprintf(
                    "summarize_comparisons failed for cutoff=%.2f: %s",
                    cutoff,
                    conditionMessage(e)
                ))
                NULL
            }
        )
        list(
            cutoff = cutoff,
            weighted_data = weighted,
            populations = populations,
            results = comparisons
        )
    })

    names(results_list) <- paste0("cutoff_", cutoffs)

    # Always compute p-values across all results
    for (i in seq_along(results_list)) {
        res <- results_list[[i]]$results
        if (!is.null(res) && nrow(res) > 0) {
            if (!("p.value" %in% names(res))) {
                df_vec <- ifelse(
                    is.na(res$n_unique_patients_completer) |
                        res$n_unique_patients_completer <= 0,
                    ifelse(
                        !is.na(res$n_completer) & res$n_completer > 0,
                        res$n_completer - 2,
                        res$n_itt - 2
                    ),
                    res$n_unique_patients_completer - 2
                )
                # ITT and AIPW use every patient, not only the adherent ones
                full_cohort <- res$Method == "ITT" |
                    startsWith(res$Method, "AIPW_")
                df_vec <- ifelse(
                    full_cohort,
                    res$n_unique_patients_itt - 2,
                    df_vec
                )
                df_vec <- pmax(1, df_vec)
                res$p.value <- ifelse(
                    res$StatName == "z-value",
                    2 * stats::pnorm(-abs(res$Statistic)),
                    2 * stats::pt(-abs(res$Statistic), df = df_vec)
                )
            }
            results_list[[i]]$results <- res
        }
    }

    if (adjust_multiplicity) {
        all_results_df <- do.call(
            rbind,
            lapply(seq_along(results_list), function(i) {
                res <- results_list[[i]]$results
                if (is.null(res) || nrow(res) == 0) {
                    return(NULL)
                }
                res$.cutoff_idx <- i
                res
            })
        )
        if (!is.null(all_results_df) && nrow(all_results_df) > 0) {
            if (is.null(adjust_methods)) {
                all_results_df$p.adjusted <- stats::p.adjust(
                    all_results_df$p.value,
                    method = adjust_method
                )
            } else {
                all_results_df$p.adjusted <- NA_real_
                idx_to_adjust <- which(
                    all_results_df$Method %in% adjust_methods
                )
                if (length(idx_to_adjust) > 0) {
                    all_results_df$p.adjusted[idx_to_adjust] <- stats::p.adjust(
                        all_results_df$p.value[idx_to_adjust],
                        method = adjust_method
                    )
                }
            }
            for (i in seq_along(results_list)) {
                cutoff_res <- all_results_df[all_results_df$.cutoff_idx == i, ]
                if (nrow(cutoff_res) > 0) {
                    cutoff_res$.cutoff_idx <- NULL
                    results_list[[i]]$results <- cutoff_res
                }
            }
        }
    }

    results_list
}

bootstrap_ps_weighted_inference <- function(
    weighted_data,
    level,
    var_map,
    include_interaction,
    corstr,
    bootstrap_reps,
    bootstrap_seed = NULL,
    estimate_aipw = FALSE,
    ps_clip_bounds = c(0.01, 0.99)
) {
    if (is.na(bootstrap_reps) || bootstrap_reps < 2) {
        rlang::abort(
            "bootstrap_reps must be at least 2 when ps_inference = 'bootstrap'."
        )
    }
    raw_data <- strip_mlpscore_derived_cols(weighted_data)
    control <- attr(weighted_data, "ps_control") %||% ps_control()
    ps_target <- attr(weighted_data, "ps_target") %||% "compliance"
    compliance_threshold <- attr(weighted_data, "compliance_threshold") %||% 0.8
    compliance_visits <- attr(weighted_data, "compliance_visits")

    resample_boot_data <- function(data) {
        if (
            (var_map$id %in% names(data)) &&
                anyDuplicated(data[[var_map$id]]) > 0
        ) {
            ids <- unique(as.character(data[[var_map$id]]))
            sampled_ids <- sample(ids, length(ids), replace = TRUE)
            pieces <- lapply(seq_along(sampled_ids), function(idx) {
                piece <- data[
                    data[[var_map$id]] == sampled_ids[idx],
                    ,
                    drop = FALSE
                ]
                piece[[var_map$id]] <- paste0(
                    piece[[var_map$id]],
                    "__boot",
                    idx
                )
                piece
            })
            dplyr::bind_rows(pieces)
        } else {
            data[
                sample.int(nrow(data), nrow(data), replace = TRUE),
                ,
                drop = FALSE
            ]
        }
    }

    boot_draws <- purrr::map_dfr(seq_len(bootstrap_reps), function(b) {
        draw_seed <- (bootstrap_seed %||% 8123L) + b
        tryCatch(
            withr::with_seed(draw_seed, {
                boot_dat <- resample_boot_data(raw_data)
                weighted_boot <- estimate_ps_and_weights(
                    boot_dat,
                    level = level,
                    var_map = var_map,
                    compliance_threshold = compliance_threshold,
                    seed = draw_seed + 1000L,
                    ps_target = ps_target,
                    control = control,
                    compliance_visits = compliance_visits
                )
                pops_boot <- get_comparison_populations(
                    weighted_boot,
                    threshold_pt = compliance_threshold,
                    threshold_obs = compliance_threshold,
                    var_map = var_map
                )
                summary_boot <- summarize_comparisons(
                    weighted_boot,
                    pops_boot,
                    level = level,
                    var_map = var_map,
                    include_interaction = include_interaction,
                    estimate_aipw = estimate_aipw,
                    corstr = corstr,
                    ps_clip_bounds = ps_clip_bounds,
                    ps_inference = "analytic"
                )
                summary_boot %>%
                    dplyr::select(.data$Method, .data$Term, .data$Estimate) %>%
                    dplyr::mutate(.bootstrap_rep = b)
            }),
            error = function(e) {
                warning(sprintf(
                    "Bootstrap replicate %d failed: %s",
                    b,
                    conditionMessage(e)
                ))
                tibble::tibble()
            }
        )
    })

    if (nrow(boot_draws) == 0) {
        return(NULL)
    }

    boot_draws %>%
        dplyr::group_by(.data$Method, .data$Term) %>%
        dplyr::summarize(
            BootstrapSE = stats::sd(.data$Estimate, na.rm = TRUE),
            BootstrapVariance = "bootstrap cluster",
            .groups = "drop"
        )
}

#' Augmented Inverse Probability Weighting Estimator
#'
#' Implements the doubly-robust augmented IPW (AIPW) estimator using the
#' efficient influence function.  The estimator is consistent when \emph{either}
#' the propensity score model \emph{or} the outcome regression model is correctly
#' specified (but not necessarily both).
#'
#' \strong{Distinction from regression-with-PS-covariate:} \code{fit_aipw}
#' provides double robustness via the augmentation term; the closely related
#' \code{\link{fit_ps_covariate_adjustment}} function (whose results appear as
#' \code{PS_adj_*} in summaries) simply adds the PS as a covariate and is
#' \emph{not} doubly robust.
#'
#' @param data data frame with PS, weights, and outcomes
#' @param ps_col name of PS column. The scores must be the probability of being
#'   in the second level of the treatment factor, as returned by
#'   \code{estimate_ps_and_weights(ps_target = "treatment")}. Scores estimated
#'   with \code{ps_target = "compliance"} are rejected.
#' @param var_map variable mapping
#' @param outcome_model_formula optional formula for outcome model
#' @param ps_clip_bounds numeric vector of length 2, bounds to clip propensity scores. Defaults to \code{c(0.01, 0.99)}.
#' @param df degrees of freedom for student-t based confidence intervals. If NULL, normal approximation is used.
#' @param cross_fit Logical; if \code{TRUE} (default), nuisance outcome models
#'   are fit by cross-fitting rather than on the sample as a whole.
#' @param n_folds Integer number of cross-fitting folds.
#' @param seed Optional seed used when constructing cross-fitting folds.
#' @param allow_cross_fit_ps Logical; if \code{TRUE}, indicates that the propensity scores in \code{ps_col} are cross-fitted (i.e., computed out-of-fold). Since propensity score estimation is decoupled from outcome model estimation, setting this to \code{TRUE} assumes that the input \code{ps_col} already contains cross-fit propensity scores, and they will be used as-is. If \code{FALSE} (default), in-sample or pre-computed propensity scores are used (a hybrid approach).
#' @details This function uses cross-fitted nuisance outcome models by default.
#'   Standard errors are computed using the influence function; if patient-level
#'   clustering is detected in the data (identified by \code{var_map$id}), a
#'   cluster-sum sandwich influence function is used for robust inference.
#' @return A list with AIPW estimate, standard error, confidence intervals, scores, and model
#' @seealso \code{\link{fit_ps_covariate_adjustment}} for the non-doubly-robust regression-with-PS-covariate alternative.
#' @export
fit_aipw <- function(
    data,
    ps_col,
    var_map = default_var_map(),
    outcome_model_formula = NULL,
    ps_clip_bounds = c(0.01, 0.99),
    df = NULL,
    cross_fit = TRUE,
    n_folds = 5,
    seed = 12345,
    allow_cross_fit_ps = FALSE
) {
    validate_input(data, "data", "data.frame")
    validate_input(ps_col, "ps_col", "character")
    validate_input(ps_clip_bounds, "ps_clip_bounds", "numeric")
    validate_input(allow_cross_fit_ps, "allow_cross_fit_ps", "logical")
    var_map <- validate_var_map(var_map)
    check_aipw_ps_target(attr(data, "ps_target"))
    if (is.null(data) || nrow(data) == 0) {
        return(NULL)
    }

    trt_col <- var_map$treatment
    out_col <- var_map$outcome

    trt_factor <- factor(data[[trt_col]])
    trt_levels <- levels(trt_factor)
    if (length(trt_levels) != 2) {
        stop(
            "AIPW estimation is currently only supported for binary treatment (exactly 2 levels). Got ",
            length(trt_levels),
            " levels."
        )
    }

    # Check outcome type using infer_outcome_type to ensure missing value safety
    is_binary <- isTRUE(infer_outcome_type(data, var_map))

    fit_outcome_nuisance <- function(train_data, formula_obj, binary_outcome) {
        if (binary_outcome) {
            stats::glm(
                formula_obj,
                data = train_data,
                family = stats::binomial(link = "logit")
            )
        } else {
            stats::lm(formula_obj, data = train_data)
        }
    }
    predict_counterfactual_means <- function(model, new_data) {
        new_data_0 <- new_data
        new_data_0[[trt_col]] <- factor(trt_levels[1], levels = trt_levels)
        mu_0 <- stats::predict(model, newdata = new_data_0, type = "response")

        new_data_1 <- new_data
        new_data_1[[trt_col]] <- factor(trt_levels[2], levels = trt_levels)
        mu_1 <- stats::predict(model, newdata = new_data_1, type = "response")

        list(mu_0 = mu_0, mu_1 = mu_1)
    }

    # Outcome model
    if (is.null(outcome_model_formula)) {
        covars <- intersect(var_map$matching_features, names(data))
        visit_col <- var_map$visit
        if (
            !is.null(visit_col) &&
                visit_col %in% names(data) &&
                length(unique(data[[visit_col]])) > 1
        ) {
            covars <- c(covars, visit_col)
        }
        if (!is.null(var_map$repeated_features)) {
            active_repeated <- intersect(var_map$repeated_features, names(data))
            if (length(active_repeated) > 0) {
                var_check <- vapply(
                    active_repeated,
                    function(col) {
                        length(unique(data[[col]][!is.na(data[[col]])])) > 1
                    },
                    logical(1)
                )
                active_repeated <- active_repeated[var_check]
                if (length(active_repeated) > 0) {
                    covars <- c(covars, active_repeated)
                }
            }
        }
        if (length(covars) > 0) {
            outcome_model_formula <- stats::as.formula(
                paste(
                    out_col,
                    "~",
                    trt_col,
                    "+",
                    paste(covars, collapse = " + ")
                )
            )
        } else {
            outcome_model_formula <- stats::as.formula(
                paste(out_col, "~", trt_col, "+", ps_col)
            )
        }
    }

    cross_fit <- isTRUE(cross_fit) && nrow(data) >= 4
    mu_0 <- rep(NA_real_, nrow(data))
    mu_1 <- rep(NA_real_, nrow(data))
    outcome_models <- list()

    if (isTRUE(cross_fit)) {
        if (".co_fold" %in% names(data) && any(!is.na(data$.co_fold))) {
            folds_present <- sort(unique(data$.co_fold[!is.na(data$.co_fold)]))
            if (length(folds_present) >= 2) {
                for (k in folds_present) {
                    test_ids <- which(data$.co_fold == k)
                    train_ids <- which(
                        data$.co_fold != k & !is.na(data$.co_fold)
                    )
                    if (length(test_ids) == 0 || length(train_ids) == 0) {
                        next
                    }
                    train_dat <- data[train_ids, , drop = FALSE]
                    test_dat <- data[test_ids, , drop = FALSE]
                    if (length(unique(train_dat[[trt_col]])) < 2) {
                        cross_fit <- FALSE
                        break
                    }
                    nuisance_model <- fit_outcome_nuisance(
                        train_dat,
                        outcome_model_formula,
                        is_binary
                    )
                    preds <- predict_counterfactual_means(
                        nuisance_model,
                        test_dat
                    )
                    mu_0[test_ids] <- preds$mu_0
                    mu_1[test_ids] <- preds$mu_1
                    outcome_models[[as.character(k)]] <- nuisance_model
                }
                if (isTRUE(cross_fit)) {
                    outcome_model <- outcome_models
                }
            } else {
                cross_fit <- FALSE
            }
        } else {
            fold_count <- min(
                as.integer(n_folds),
                if (
                    (var_map$id %in% names(data)) &&
                        anyDuplicated(data[[var_map$id]]) > 0
                ) {
                    length(unique(data[[var_map$id]]))
                } else {
                    nrow(data)
                }
            )
            if (fold_count >= 2) {
                splits <- withr::with_seed(seed, {
                    if (
                        (var_map$id %in% names(data)) &&
                            anyDuplicated(data[[var_map$id]]) > 0
                    ) {
                        rsample::group_vfold_cv(
                            data,
                            group = var_map$id,
                            v = fold_count
                        )
                    } else {
                        rsample::vfold_cv(data, v = fold_count)
                    }
                })
                for (k in seq_len(nrow(splits))) {
                    train_dat <- rsample::analysis(splits$splits[[k]])
                    test_dat <- rsample::assessment(splits$splits[[k]])
                    test_ids <- rsample::complement(splits$splits[[k]])
                    if (length(unique(train_dat[[trt_col]])) < 2) {
                        cross_fit <- FALSE
                        break
                    }
                    nuisance_model <- fit_outcome_nuisance(
                        train_dat,
                        outcome_model_formula,
                        is_binary
                    )
                    preds <- predict_counterfactual_means(
                        nuisance_model,
                        test_dat
                    )
                    mu_0[test_ids] <- preds$mu_0
                    mu_1[test_ids] <- preds$mu_1
                    outcome_models[[k]] <- nuisance_model
                }
                if (isTRUE(cross_fit)) {
                    outcome_model <- outcome_models
                }
            } else {
                cross_fit <- FALSE
            }
        }
    }

    if (!isTRUE(cross_fit)) {
        fitted_model <- fit_outcome_nuisance(
            data,
            outcome_model_formula,
            is_binary
        )
        preds <- predict_counterfactual_means(fitted_model, data)
        mu_0 <- preds$mu_0
        mu_1 <- preds$mu_1
        outcome_model <- fitted_model
    }

    # AIPW estimator
    ps <- data[[ps_col]]
    # Clip ps defensively to avoid division by zero or negative values.
    # Use a strict interior epsilon (1e-6) beyond the user-supplied clip_bounds
    # to guarantee denominators ps and (1-ps) are never exactly 0 or 1.
    ps_eps <- 1e-6
    ps <- pmax(ps_clip_bounds[1], pmin(ps_clip_bounds[2], ps))
    ps <- pmax(ps_eps, pmin(1 - ps_eps, ps))

    trt <- as.numeric(data[[trt_col]] == trt_levels[2])
    raw_y <- data[[out_col]]
    if (is_binary) {
        if (is.factor(raw_y)) {
            y_levels <- levels(raw_y)
            if (length(y_levels) >= 2) {
                y <- as.numeric(raw_y == y_levels[2])
            } else {
                y <- as.numeric(as.character(raw_y))
            }
        } else if (is.logical(raw_y)) {
            y <- as.numeric(raw_y)
        } else {
            y_char <- as.character(raw_y)
            y_vals <- sort(unique(y_char[!is.na(y_char)]))
            if (length(y_vals) == 2) {
                y <- as.numeric(y_char == y_vals[2])
            } else {
                y <- suppressWarnings(as.numeric(raw_y))
            }
        }
    } else {
        y <- as.numeric(raw_y)
    }

    # AIPW scores formula
    aipw_scores <- mu_1 -
        mu_0 +
        trt * (y - mu_1) / ps -
        (1 - trt) * (y - mu_0) / (1 - ps)

    # Estimate and standard error using the influence function
    estimate <- mean(aipw_scores, na.rm = TRUE)
    n_valid <- sum(!is.na(aipw_scores))

    # Clustering awareness
    cluster_col <- var_map$id
    use_clustering <- !is.null(cluster_col) &&
        (cluster_col %in% names(data)) &&
        (length(unique(data[[cluster_col]])) < nrow(data))

    if (n_valid > 1) {
        if (use_clustering) {
            cluster_ids <- data[[cluster_col]]
            centered_scores <- aipw_scores - estimate
            cluster_sums <- tapply(
                centered_scores,
                cluster_ids,
                sum,
                na.rm = TRUE
            )
            M <- length(cluster_sums)
            if (M > 1) {
                se <- (1 / n_valid) *
                    sqrt((M / (M - 1)) * sum(cluster_sums^2, na.rm = TRUE))
            } else {
                se <- NA_real_
            }
        } else {
            se <- sqrt(var(aipw_scores, na.rm = TRUE) / n_valid)
        }
    } else {
        se <- NA_real_
    }

    crit <- if (!is.null(df) && df > 0) stats::qt(0.975, df) else 1.96

    list(
        estimate = estimate,
        se = se,
        ci = if (!is.na(se)) {
            c(estimate - crit * se, estimate + crit * se)
        } else {
            c(NA_real_, NA_real_)
        },
        scores = aipw_scores,
        outcome_model = outcome_model,
        cross_fit = isTRUE(cross_fit),
        folds = if (isTRUE(cross_fit) && is.list(outcome_model)) {
            length(outcome_model)
        } else {
            1L
        }
    )
}

#' Print method for mlpscore_population
#'
#' Prints a summary of the comparison populations (ITT, PP_pt, PP_obs).
#'
#' @param x object of class mlpscore_population
#' @param ... unused
#' @keywords internal
#' @export
print.mlpscore_population <- function(x, ...) {
    cat("MLPScore Comparison Populations Object\n")
    cat("--------------------------------------\n")
    cat("Populations included: ", paste(names(x), collapse = ", "), "\n")
    for (name in names(x)) {
        df <- x[[name]]
        n_obs <- nrow(df)
        vm <- attr(df, "var_map") %||% default_var_map()
        n_pts <- if (vm$id %in% names(df)) length(unique(df[[vm$id]])) else 0
        cat(sprintf(
            "  - %s: %d observations (%d unique patients)\n",
            name,
            n_obs,
            n_pts
        ))
    }
    caveat <- attr(x$PP_obs, "estimand_caveat")
    if (!is.null(caveat)) {
        cat("\nEstimand Caveat (PP_obs):\n")
        cat(caveat, "\n")
    }
    invisible(x)
}
