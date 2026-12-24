#' Run Propensity Score Analysis on Real/Synthetic Clinical Trial Data
#'
#' @param data data frame, defaults to NULL (loads adherence_trial from package)
#' @param compliance_threshold numeric threshold (default 0.8)
#' @param seed integer seed (default 12345)
#' @param include_interaction logical, whether outcome models should include a
#'   Treatment-by-visit interaction (default FALSE)
#' @param ps_target character, \code{"compliance"} (default; legacy alias
#'   \code{"completer"}) to model the probability of entering the adherence
#'   analysis subset, or \code{"treatment"} for standard
#'   treatment propensity scores. See \code{\link{estimate_ps_and_weights}}.
#' @param drop_na_outcomes logical; if \code{TRUE}, rows with missing outcomes
#'   are dropped with a warning. If \code{FALSE} (default), the function stops
#'   to avoid silently switching to a complete-case analysis.
#'
#' @return A list containing the results summary and diagnostics
#' @export
run_real_data_analysis <- function(
    data = NULL,
    compliance_threshold = 0.80,
    seed = 12345,
    include_interaction = FALSE,
    ps_target = c("compliance", "completer", "treatment"),
    drop_na_outcomes = FALSE
) {
    ps_target <- resolve_ps_target(ps_target)
    if (is.null(data)) {
        # Check if adherence_trial is loaded, else load it
        if (!exists("adherence_trial")) {
            utils::data(
                "adherence_trial",
                package = "MLPScore",
                envir = environment()
            )
        }
        data <- adherence_trial
    }

    # Map the real columns to the pipeline's expected format
    required_cols <- c(
        "id",
        "visit_month",
        "Treatment_Arm",
        "TakingAdherence",
        "Response"
    )
    missing <- setdiff(required_cols, colnames(data))
    if (length(missing) > 0) {
        stop(
            "Data is missing required columns: ",
            paste(missing, collapse = ", ")
        )
    }

    trt_levels <- unique(as.character(data$Treatment_Arm))
    trt_levels <- trt_levels[!is.na(trt_levels)]
    if (length(trt_levels) != 2) {
        stop(sprintf(
            "Treatment_Arm must have exactly 2 levels; found %d: %s",
            length(trt_levels),
            paste(trt_levels, collapse = ", ")
        ))
    }

    mapped_data <- data %>%
        dplyr::mutate(
            PatientID = as.character(id),
            VisitNumber = as.numeric(visit_month),
            Treatment = factor(Treatment_Arm, levels = sort(trt_levels)),
            Age = if ("age" %in% colnames(data)) {
                as.numeric(age)
            } else {
                warning("Column 'age' not found; Age set to NA.")
                NA_real_
            },
            GenderRef = if ("gender" %in% colnames(data)) {
                factor(ifelse(gender == "Male", 1, 0), levels = c(0, 1))
            } else {
                warning("Column 'gender' not found; GenderRef set to NA.")
                factor(NA_character_, levels = c("0", "1"))
            },
            DiseaseSeverity = if ("SeverityScore" %in% colnames(data)) {
                as.numeric(SeverityScore)
            } else {
                warning(
                    "Column 'SeverityScore' not found; DiseaseSeverity set to NA."
                )
                NA_real_
            },
            # FunctionScore is inversely related to comorbidity burden, so invert/scale proxy.
            ComorbidityIndex = if ("FunctionScore" %in% colnames(data)) {
                function_num <- as.numeric(FunctionScore)
                if (all(is.na(function_num))) {
                    warning(
                        "Column 'FunctionScore' is entirely missing; ComorbidityIndex set to NA."
                    )
                    NA_real_
                } else if (
                    length(unique(function_num[!is.na(function_num)])) <= 1
                ) {
                    warning(
                        "Column 'FunctionScore' has zero variance; ComorbidityIndex set to NA."
                    )
                    NA_real_
                } else {
                    as.numeric(scale(-function_num))
                }
            } else {
                warning(
                    "Column 'FunctionScore' not found; ComorbidityIndex set to NA."
                )
                NA_real_
            },
            Adherence = as.numeric(TakingAdherence) / 100,
            Compliant = factor(
                ifelse(Adherence >= compliance_threshold, 1, 0),
                levels = c(0, 1)
            ),
            Outcome = as.numeric(Response)
        )
    if ("ConcurrentMedication" %in% colnames(data)) {
        mapped_data$ConcurrentMedication <- factor(
            data$ConcurrentMedication,
            levels = c(0, 1)
        )
    } else {
        warning(
            "ConcurrentMedication not found in data; column will be omitted from repeated_features."
        )
    }
    if ("SymptomScore" %in% colnames(data)) {
        mapped_data$SymptomScore <- as.numeric(data$SymptomScore)
    } else {
        warning(
            "SymptomScore not found in data; column will be omitted from repeated_features."
        )
    }
    n_missing_outcomes <- sum(is.na(mapped_data$Outcome))
    if (n_missing_outcomes > 0) {
        if (!isTRUE(drop_na_outcomes)) {
            rlang::abort(c(
                "Outcome contains missing values.",
                x = "run_real_data_analysis() now stops by default instead of silently doing a complete-case outcome analysis.",
                i = "Set drop_na_outcomes = TRUE to drop rows with missing Outcome, or impute outcomes before analysis."
            ))
        }

        n_pre <- nrow(mapped_data)
        mapped_data <- mapped_data %>% dplyr::filter(!is.na(Outcome))
        n_post <- nrow(mapped_data)
        n_dropped <- n_pre - n_post
        warning(sprintf(
            "Dropped %d of %d rows (%.1f%%) with missing Outcome (Response). ITT/PP populations are computed on the complete-case subset; consider multiple imputation for a valid ITT analysis.",
            n_dropped,
            n_pre,
            100 * n_dropped / n_pre
        ))
    }

    candidate_matching <- c(
        "Age",
        "GenderRef",
        "DiseaseSeverity",
        "ComorbidityIndex"
    )
    zero_var_cols <- vapply(
        candidate_matching,
        function(col) {
            if (!col %in% names(mapped_data)) {
                return(TRUE)
            }
            vals <- mapped_data[[col]]
            length(unique(vals[!is.na(vals)])) <= 1
        },
        logical(1)
    )
    na_cols <- vapply(
        candidate_matching,
        function(col) {
            if (!col %in% names(mapped_data)) {
                return(TRUE)
            }
            any(is.na(mapped_data[[col]]))
        },
        logical(1)
    )
    if (any(zero_var_cols)) {
        warning(
            "Zero-variance or entirely NA/missing covariates detected and excluded from matching_features: ",
            paste(candidate_matching[zero_var_cols], collapse = ", "),
            ". The PS model will not include these terms."
        )
    }
    cols_to_exclude_due_to_na <- na_cols & !zero_var_cols
    if (any(cols_to_exclude_due_to_na)) {
        warning(
            "NA-containing covariates detected and removed from matching_features: ",
            paste(
                candidate_matching[cols_to_exclude_due_to_na],
                collapse = ", "
            ),
            ". The PS model will not include these terms to prevent row drops."
        )
    }
    active_matching <- candidate_matching[
        !zero_var_cols & !na_cols & candidate_matching %in% names(mapped_data)
    ]
    active_repeated <- intersect(
        c("ConcurrentMedication", "SymptomScore"),
        names(mapped_data)
    )

    attr(mapped_data, "outcome_type") <- "continuous"

    var_map <- default_var_map(
        id = "PatientID",
        adherence = "Adherence",
        treatment = "Treatment",
        outcome = "Outcome",
        visit = "VisitNumber",
        matching_features = active_matching,
        repeated_features = if (length(active_repeated) > 0) {
            active_repeated
        } else {
            NULL
        }
    )

    # 1. Estimate propensity scores and weights at observation level
    weighted_obs <- estimate_ps_and_weights(
        mapped_data,
        level = "obs",
        stabilize = TRUE,
        var_map = var_map,
        compliance_threshold = compliance_threshold,
        seed = seed,
        ps_target = ps_target
    )

    # 2. Get populations
    pops_obs <- get_comparison_populations(
        weighted_obs,
        threshold_pt = compliance_threshold,
        threshold_obs = compliance_threshold,
        var_map = var_map
    )

    # 3. Summarize comparisons at observation level
    results_obs <- summarize_comparisons(
        weighted_obs,
        pops_obs,
        level = "obs",
        var_map = var_map,
        include_interaction = include_interaction
    )

    # 4. Get patient-level analysis
    weighted_pt <- estimate_ps_and_weights(
        mapped_data,
        level = "pt",
        stabilize = TRUE,
        var_map = var_map,
        compliance_threshold = compliance_threshold,
        seed = seed + 1L,
        ps_target = ps_target
    )

    pops_pt <- get_comparison_populations(
        weighted_pt,
        threshold_pt = compliance_threshold,
        threshold_obs = compliance_threshold,
        var_map = var_map
    )

    results_pt <- summarize_comparisons(
        weighted_pt,
        pops_pt,
        level = "pt",
        var_map = var_map,
        include_interaction = include_interaction
    )

    # 5. Calculate diagnostics
    diag_obs <- calculate_ps_diagnostics(weighted_obs, var_map = var_map)
    diag_pt <- calculate_ps_diagnostics(weighted_pt, var_map = var_map)

    list(
        results_obs = results_obs,
        results_pt = results_pt,
        diagnostics_obs = diag_obs,
        diagnostics_pt = diag_pt
    )
}
