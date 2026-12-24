#' Weighted Variance (Lumley 2004)
#'
#' Computes unbiased variance estimate for survey-weighted data.
#' @param x numeric vector
#' @param w numeric vector of weights
#' @return numeric, estimated variance
#' @references Lumley, T. (2004). Analysis of Complex Survey Samples. Journal of Statistical Software.
#' @export
weighted_variance <- function(x, w) {
    keep <- is.finite(x) & is.finite(w)
    x <- x[keep]
    w <- w[keep]
    if (length(x) <= 1 || length(w) <= 1 || sum(w) <= 0) {
        return(NA_real_)
    }
    m <- sum(w * x) / sum(w)
    denom <- sum(w) - sum(w^2) / sum(w)
    if (!is.finite(denom) || denom <= 0) {
        return(NA_real_)
    }
    sum(w * (x - m)^2) / denom
}

# Weighted mean over the rows where both the value and its weight are usable
weighted_mean_finite <- function(x, w) {
    keep <- is.finite(x) & is.finite(w)
    sum(w[keep] * x[keep]) / sum(w[keep])
}

resolve_group_col <- function(weighted_data, var_map, ps_target = NULL) {
    trt_col <- var_map[["treatment"]] %||% "Treatment"
    comp_col <- var_map[["compliant"]] %||% "Compliant"

    if (is.null(ps_target)) {
        ps_target <- attr(weighted_data, "ps_target") %||% "compliance"
    }

    # Explicit priority: user can override via ps_target
    if (
        identical(ps_target, "treatment") && trt_col %in% names(weighted_data)
    ) {
        return(trt_col)
    }

    # Check compliance column has variation
    if (comp_col %in% names(weighted_data)) {
        comp_vals <- weighted_data[[comp_col]]
        comp_vals <- comp_vals[!is.na(comp_vals)]
        if (
            length(unique(comp_vals)) >= 2 ||
                !(trt_col %in% names(weighted_data))
        ) {
            return(comp_col)
        }
        # If it has < 2 levels AND trt_col is present, we fall back to trt_col
        rlang::warn(c(
            "Compliance column has < 2 levels; falling back to treatment.",
            i = paste0(
                "Unique values in '",
                comp_col,
                "': ",
                paste(unique(comp_vals), collapse = ", ")
            )
        ))
        return(trt_col)
    }

    if (trt_col %in% names(weighted_data)) {
        return(trt_col)
    }

    rlang::abort(
        c(
            "Cannot determine grouping column.",
            i = paste0(
                "Provide either '",
                comp_col,
                "' or '",
                trt_col,
                "' in the data."
            )
        ),
        class = "mlpscore_error_no_group_col"
    )
}

#' Calculate PS diagnostics (SMD, ESS, Overlap)
#'
#' Calculates Standardized Mean Differences (SMD), Effective Sample Size (ESS),
#' and propensity score overlap. For weighted variance, an unbiased estimator
#' (Lumley, 2004) is used.
#'
#' @param weighted_data data frame with weights and propensity scores.
#' @param var_map list, a mapping of database columns (defaults to \code{default_var_map()}).
#' @param smd_categorical_method character, method for summarizing SMD of categorical
#'   variables. \code{"max"} (default) uses the maximum absolute SMD among the categories,
#'   whereas \code{"mean"} uses the mean absolute SMD.
#' @param group_col character, name of column to group by for balance assessment.
#' @param smd_denominator character, standard deviation denominator for SMD calculation.
#'   Either \code{"pooled"} (default), \code{"treated"}, or \code{"control"}.
#'
#' @return A list containing SMD table, ESS table, and overlap data. The
#'   \code{Compliant} column of the overlap data holds the values of
#'   \code{group_col}, which is the treatment column when the scores were
#'   estimated with \code{ps_target = "treatment"}.
#' @references Lumley, T. (2004). Analysis of Complex Survey Samples. Journal of Statistical Software.
#' @export
calculate_ps_diagnostics <- function(
    weighted_data,
    var_map = default_var_map(),
    smd_categorical_method = c("max", "mean"),
    group_col = NULL,
    smd_denominator = c("pooled", "treated", "control")
) {
    var_map <- validate_var_map(var_map)
    smd_categorical_method <- match.arg(smd_categorical_method)
    smd_denominator <- match.arg(smd_denominator)
    covars <- intersect(var_map$matching_features, names(weighted_data))
    if (var_map$visit %in% names(weighted_data)) {
        covars <- c(covars, var_map$visit)
    }
    compliant_col <- var_map[["compliant"]] %||% "Compliant"
    trt_col <- var_map[["treatment"]] %||% "Treatment"

    if (is.null(group_col)) {
        group_col <- resolve_group_col(weighted_data, var_map)
    }

    if (!(group_col %in% names(weighted_data))) {
        stop("Grouping column '", group_col, "' not found in weighted_data.")
    }
    weight_cols <- get_weight_cols(weighted_data)

    # Validate each weight column in the data
    for (w in weight_cols) {
        validate_weights(
            weighted_data[[w]],
            context = paste0("Weight column '", w, "'"),
            allow_na = TRUE,
            allow_infinite = TRUE
        )
    }

    calc_smd <- function(df, weight_col = NULL) {
        grp_vals <- factor(df[[group_col]])
        grp_lvls <- levels(grp_vals)
        if (length(grp_lvls) < 2) {
            res <- rep(NA_real_, length(covars))
            names(res) <- covars
            return(res)
        }
        grp_indicator <- as.numeric(grp_vals == grp_lvls[2])
        weights_all <- if (is.null(weight_col)) {
            rep(1, nrow(df))
        } else {
            df[[weight_col]]
        }
        sapply(covars, function(v) {
            raw_col <- df[[v]]
            if (is.factor(raw_col) || is.character(raw_col)) {
                lvls <- levels(factor(raw_col))
                if (length(lvls) < 2) {
                    return(NA_real_)
                }
                # Two levels mirror each other; with more, every level counts
                if (length(lvls) == 2) {
                    lvls <- lvls[2]
                }
                smds <- sapply(lvls, function(lvl) {
                    x <- as.numeric(raw_col == lvl)
                    t1 <- x[grp_indicator == 1]
                    t0 <- x[grp_indicator == 0]
                    w1 <- weights_all[grp_indicator == 1]
                    w0 <- weights_all[grp_indicator == 0]
                    if (length(t1) == 0 || length(t0) == 0) {
                        return(NA_real_)
                    }
                    m1 <- weighted_mean_finite(t1, w1)
                    m0 <- weighted_mean_finite(t0, w0)
                    v1 <- weighted_variance(t1, w1)
                    v0 <- weighted_variance(t0, w0)
                    denom <- switch(
                        smd_denominator,
                        pooled = sqrt((v1 + v0) / 2),
                        treated = sqrt(v1),
                        control = sqrt(v0)
                    )
                    if (!is.finite(denom) || denom == 0) {
                        return(NA_real_)
                    }
                    (m1 - m0) / denom
                })
                smds <- smds[is.finite(smds)]
                if (length(smds) == 0) {
                    return(NA_real_)
                }
                if (smd_categorical_method == "max") {
                    return(max(abs(smds)))
                } else {
                    return(mean(abs(smds)))
                }
            }
            x <- suppressWarnings(as.numeric(as.character(raw_col)))
            t1 <- x[grp_indicator == 1]
            t0 <- x[grp_indicator == 0]
            w1 <- weights_all[grp_indicator == 1]
            w0 <- weights_all[grp_indicator == 0]
            if (length(t1) == 0 || length(t0) == 0) {
                return(NA_real_)
            }
            m1 <- weighted_mean_finite(t1, w1)
            m0 <- weighted_mean_finite(t0, w0)
            v1 <- weighted_variance(t1, w1)
            v0 <- weighted_variance(t0, w0)
            denom <- switch(
                smd_denominator,
                pooled = sqrt((v1 + v0) / 2),
                treated = sqrt(v1),
                control = sqrt(v0)
            )
            if (!is.finite(denom) || denom == 0) {
                return(NA_real_)
            }
            (m1 - m0) / denom
        })
    }

    # Use tidyverse/purrr to build the SMD list
    methods_to_calc <- c(
        list(Unweighted = NULL),
        as.list(stats::setNames(weight_cols, weight_cols))
    )
    smd_list <- purrr::map(methods_to_calc, function(w) {
        unname(calc_smd(weighted_data, w))
    })
    smd_df <- smd_list %>%
        dplyr::bind_cols() %>%
        dplyr::mutate(Variable = covars, .before = 1)

    ess_list <- purrr::map_dbl(weight_cols, function(w) {
        weights <- weighted_data[[w]]
        weights <- weights[is.finite(weights)]
        if (length(weights) == 0 || sum(weights) == 0) {
            return(0)
        }
        (sum(weights)^2) / sum(weights^2)
    })
    names(ess_list) <- weight_cols
    ess_df <- data.frame(
        Method = names(ess_list),
        ESS = ess_list,
        Original_N = nrow(weighted_data)
    )

    ps_cols <- get_ps_cols(weighted_data)
    overlap_data <- weighted_data %>%
        dplyr::as_tibble() %>%
        dplyr::select(
            Compliant = dplyr::all_of(group_col),
            dplyr::all_of(ps_cols)
        ) %>%
        tidyr::pivot_longer(
            cols = dplyr::all_of(ps_cols),
            names_to = "Method",
            values_to = "PS"
        )
    attr(overlap_data, "group_label") <- if (
        identical(group_col, compliant_col)
    ) {
        "Compliant"
    } else {
        group_col
    }

    res <- list(SMD = smd_df, ESS = ess_df, Overlap = overlap_data)
    class(res) <- c("mlpscore_diagnostics", class(res))
    res
}

#' Check positivity violations in propensity scores
#'
#' @param weighted_data data frame with propensity scores
#' @param ps_col character, name of the propensity score column
#' @param trim_quantiles numeric vector, quantiles for trimming identification
#' @param low_threshold numeric positivity lower threshold (default 0.05)
#' @param high_threshold numeric positivity upper threshold (default 0.95)
#' @param treatment_col character treatment column used for arm-level checks
#' @param var_map optional variable map used to infer the treatment column when
#'   \code{treatment_col} is not supplied
#'
#' @return A list with violation counts and overlap range
#' @examples
#' dat <- data.frame(ps_glm = c(0.1, 0.5, 0.9), Treatment = factor(c("A", "A", "B")))
#' check_positivity(dat, "ps_glm")
#' @export
check_positivity <- function(
    weighted_data,
    ps_col,
    trim_quantiles = c(0.01, 0.99),
    low_threshold = 0.05,
    high_threshold = 0.95,
    treatment_col = NULL,
    var_map = NULL
) {
    if (
        length(trim_quantiles) != 2 ||
            trim_quantiles[1] >= trim_quantiles[2] ||
            any(trim_quantiles < 0 | trim_quantiles > 1)
    ) {
        stop(
            "trim_quantiles must be a length-2 numeric vector with 0 <= q[1] < q[2] <= 1."
        )
    }
    if (
        low_threshold >= high_threshold ||
            low_threshold < 0 ||
            high_threshold > 1
    ) {
        stop(
            "low_threshold and high_threshold must satisfy 0 <= low_threshold < high_threshold <= 1."
        )
    }
    if (!(ps_col %in% names(weighted_data))) {
        stop(sprintf(
            "Column '%s' not found in weighted_data. Available columns: %s",
            ps_col,
            paste(names(weighted_data), collapse = ", ")
        ))
    }
    if (is.null(treatment_col)) {
        treatment_col <- if (!is.null(var_map)) {
            var_map$treatment
        } else {
            "Treatment"
        }
    }
    ps_vals <- weighted_data[[ps_col]]
    by_arm <- list()
    if (treatment_col %in% names(weighted_data)) {
        trt_vals <- as.character(weighted_data[[treatment_col]])
        for (arm in unique(stats::na.omit(trt_vals))) {
            arm_ps <- ps_vals[trt_vals == arm]
            arm_rng <- if (all(is.na(arm_ps))) {
                c(NA_real_, NA_real_)
            } else {
                range(arm_ps, na.rm = TRUE)
            }
            by_arm[[arm]] <- list(
                extreme_low = sum(arm_ps < low_threshold, na.rm = TRUE),
                extreme_high = sum(arm_ps > high_threshold, na.rm = TRUE),
                overlap_range = arm_rng
            )
        }
    }
    overall_range <- if (all(is.na(ps_vals))) {
        c(NA_real_, NA_real_)
    } else {
        range(ps_vals, na.rm = TRUE)
    }
    quant_bounds <- if (all(is.na(ps_vals))) {
        c(NA_real_, NA_real_)
    } else {
        quantile(ps_vals, trim_quantiles, na.rm = TRUE)
    }
    out <- list(
        extreme_low = sum(ps_vals < low_threshold, na.rm = TRUE),
        extreme_high = sum(ps_vals > high_threshold, na.rm = TRUE),
        overlap_range = overall_range,
        quantile_bounds = quant_bounds,
        by_treatment = by_arm,
        n_missing = sum(is.na(ps_vals)),
        n_total = length(ps_vals),
        valid = !all(is.na(ps_vals))
    )
    if (!out$valid) {
        warning(sprintf(
            "All %d values of '%s' are NA; positivity check is invalid.",
            out$n_total,
            ps_col
        ))
    }
    attr(out, "low_threshold") <- low_threshold
    attr(out, "high_threshold") <- high_threshold
    attr(out, "ps_col") <- ps_col
    class(out) <- c("mlpscore_positivity_check", class(out))
    out
}

#' @export
print.mlpscore_positivity_check <- function(x, ...) {
    cat("MLPScore Positivity Check Results\n")
    cat("=================================\n")
    cat(sprintf("PS column:          %s\n", attr(x, "ps_col") %||% "unknown"))
    cat(sprintf("Valid check:        %s\n", x$valid))
    cat(sprintf("Total observations: %d\n", x$n_total))
    cat(sprintf("Missing values:     %d\n", x$n_missing))
    cat(sprintf(
        "Overall PS range:   [%.4f, %.4f]\n",
        x$overlap_range[1],
        x$overlap_range[2]
    ))
    cat(sprintf(
        "Extreme low (< %.3f): %d (%.2f%%)\n",
        attr(x, "low_threshold") %||% 0.05,
        x$extreme_low,
        100 * x$extreme_low / x$n_total
    ))
    cat(sprintf(
        "Extreme high (> %.3f): %d (%.2f%%)\n",
        attr(x, "high_threshold") %||% 0.95,
        x$extreme_high,
        100 * x$extreme_high / x$n_total
    ))

    if (length(x$by_treatment) > 0) {
        cat("\nBy Treatment Arm:\n")
        for (arm in names(x$by_treatment)) {
            arm_info <- x$by_treatment[[arm]]
            cat(sprintf("  - Arm %s:\n", arm))
            cat(sprintf(
                "    Range:              [%.4f, %.4f]\n",
                arm_info$overlap_range[1],
                arm_info$overlap_range[2]
            ))
            cat(sprintf(
                "    Extreme low (< %.3f): %d\n",
                attr(x, "low_threshold") %||% 0.05,
                arm_info$extreme_low
            ))
            cat(sprintf(
                "    Extreme high (> %.3f): %d\n",
                attr(x, "high_threshold") %||% 0.95,
                arm_info$extreme_high
            ))
        }
    }
    invisible(x)
}

#' Generate calibration data for PS models
#'
#' @param weighted_data data frame with weights and scores
#' @param ps_col character, name of the PS column
#' @param n_bins integer, number of deciles
#' @param var_map list, a mapping of database columns (defaults to default_var_map())
#'
#' @return A data frame with predicted vs observed rates. The observed rate is
#'   the share of adherent rows or, when the scores were estimated with
#'   \code{ps_target = "treatment"}, the share of rows in the second treatment arm.
#' @export
get_calibration_data <- function(
    weighted_data,
    ps_col,
    n_bins = 10,
    var_map = default_var_map()
) {
    var_map <- validate_var_map(var_map)
    compliant_col <- var_map[["compliant"]] %||% "Compliant"
    trt_col <- var_map[["treatment"]] %||% "Treatment"
    if (!(ps_col %in% names(weighted_data))) {
        stop("PS column '", ps_col, "' not found in weighted_data.")
    }
    # Compare the scores with the event they model
    is_trt_target <- identical(attr(weighted_data, "ps_target"), "treatment")
    target_col <- if (is_trt_target) trt_col else compliant_col
    if (!(target_col %in% names(weighted_data))) {
        stop(
            if (is_trt_target) "Treatment" else "Compliance",
            " column '",
            target_col,
            "' not found in weighted_data."
        )
    }
    y_vals <- if (is_trt_target) {
        treatment_indicator(weighted_data[[target_col]])
    } else {
        as.numeric(as.character(weighted_data[[target_col]]))
    }
    n_bins <- as.integer(n_bins)
    if (is.na(n_bins) || length(n_bins) != 1 || n_bins < 1) {
        stop("n_bins must be a single positive integer.")
    }
    ps_vals <- weighted_data[[ps_col]]
    if (length(ps_vals) == 0 || all(is.na(ps_vals))) {
        res <- data.frame(
            bin = seq_len(n_bins),
            mean_pred = NA_real_,
            observed_rate = NA_real_,
            stringsAsFactors = FALSE
        )
        class(res) <- c("mlpscore_calibration", class(res))
        return(res)
    }

    # Sparse calibration decile check
    n_unique_ps <- length(unique(stats::na.omit(ps_vals)))
    if (n_unique_ps > 1 && n_bins >= n_unique_ps) {
        old_bins <- n_bins
        n_bins <- max(1, n_unique_ps - 1)
        warning(sprintf(
            "n_bins (%d) is >= number of unique PS values (%d). Dynamically reduced n_bins to %d to avoid empty/degenerate binning.",
            old_bins,
            n_unique_ps,
            n_bins
        ))
    }

    if (any(ps_vals < 0 | ps_vals > 1, na.rm = TRUE)) {
        n_oob <- sum(ps_vals < 0 | ps_vals > 1, na.rm = TRUE)
        warning(sprintf(
            "PS column '%s' has %d values outside [0, 1]; clipped for binning.",
            ps_col,
            n_oob
        ))
        ps_vals <- pmax(0, pmin(1, ps_vals))
        weighted_data[[ps_col]] <- ps_vals
    }
    probs <- seq(0, 1, length.out = n_bins + 1)
    brks <- quantile(ps_vals, probs = probs, na.rm = TRUE)
    if (length(unique(brks)) > 1) {
        brks <- unique(brks)
    } else {
        brks <- seq(0, 1, length.out = n_bins + 1)
    }
    bin_factor <- cut(
        ps_vals,
        breaks = brks,
        labels = FALSE,
        include.lowest = TRUE
    )

    res <- weighted_data %>%
        dplyr::mutate(bin = bin_factor, Compliant_num = !!y_vals) %>%
        dplyr::group_by(bin) %>%
        dplyr::summarize(
            mean_pred = mean(!!rlang::sym(ps_col), na.rm = TRUE),
            observed_rate = mean(Compliant_num, na.rm = TRUE),
            .groups = "drop"
        )
    max_bin <- max(c(n_bins, bin_factor), na.rm = TRUE)
    res <- dplyr::left_join(data.frame(bin = seq_len(max_bin)), res, by = "bin")
    class(res) <- c("mlpscore_calibration", class(res))

    # Calculate Cox/logistic calibration slope and intercept on the logit scale
    ps_clipped <- pmax(1e-5, pmin(1 - 1e-5, ps_vals))
    logit_ps <- stats::qlogis(ps_clipped)

    cal_slope <- NA_real_
    cal_intercept <- NA_real_
    if (
        length(unique(y_vals[!is.na(y_vals)])) == 2 &&
            length(unique(logit_ps[!is.na(logit_ps)])) > 1
    ) {
        cal_fit <- tryCatch(
            {
                stats::glm(
                    y_vals ~ logit_ps,
                    family = stats::binomial(link = "logit")
                )
            },
            error = function(e) NULL
        )
        if (!is.null(cal_fit)) {
            cal_intercept <- as.numeric(stats::coef(cal_fit)[1])
            cal_slope <- as.numeric(stats::coef(cal_fit)[2])
        }
    }
    attr(res, "calibration_slope") <- cal_slope
    attr(res, "calibration_intercept") <- cal_intercept

    # Brier score and ROC AUC using yardstick for proper probabilistic
    # calibration assessment (Steyerberg 2010).
    # Both metrics are computed on complete cases only.
    complete_idx <- !is.na(y_vals) & !is.na(ps_clipped)
    brier_score <- NA_real_
    roc_auc_val <- NA_real_
    if (sum(complete_idx) > 1 && length(unique(y_vals[complete_idx])) == 2) {
        ys_df <- data.frame(
            truth = factor(y_vals[complete_idx], levels = c(0, 1)),
            .pred_1 = ps_clipped[complete_idx],
            .pred_0 = 1 - ps_clipped[complete_idx],
            stringsAsFactors = FALSE
        )
        brier_score <- tryCatch(
            {
                yardstick::brier_class(ys_df, truth, `.pred_0`)$.estimate
            },
            error = function(e) NA_real_
        )
        roc_auc_val <- tryCatch(
            {
                yardstick::roc_auc(
                    ys_df,
                    truth,
                    `.pred_1`,
                    event_level = "second"
                )$.estimate
            },
            error = function(e) NA_real_
        )
    }
    attr(res, "brier_score") <- brier_score
    attr(res, "roc_auc") <- roc_auc_val

    res
}

#' Generate calibration data for multiple PS methods
#'
#' @param weighted_data data frame with weights and scores
#' @param ps_cols character vector of PS column names (defaults to all columns matching '^ps_')
#' @param n_bins integer, number of deciles
#' @param var_map list, a mapping of database columns (defaults to default_var_map())
#'
#' @return A data frame with predicted vs observed rates for each method
#' @export
get_calibration_data_multi <- function(
    weighted_data,
    ps_cols = NULL,
    n_bins = 10,
    var_map = default_var_map()
) {
    var_map <- validate_var_map(var_map)
    if (is.null(ps_cols)) {
        ps_cols <- get_ps_cols(weighted_data)
    }
    if (length(ps_cols) == 0) {
        stop("No PS columns found in weighted_data.")
    }

    results <- lapply(ps_cols, function(col) {
        cal <- get_calibration_data(
            weighted_data,
            ps_col = col,
            n_bins = n_bins,
            var_map = var_map
        )
        class(cal) <- setdiff(class(cal), "mlpscore_calibration")
        cal$Method <- col
        cal
    })

    res <- do.call(rbind, results)
    class(res) <- c("mlpscore_calibration_multi", class(res))
    res
}

#' Comprehensive Weight Diagnostics
#'
#' Computes summary statistics, range, coefficient of variation,
#' and Effective Sample Size (ESS) for propensity score weights.
#'
#' @param weights numeric vector of weights.
#' @param label character, label for the weight column/method.
#' @return A tibble with diagnostic summary statistics.
#' @export
diagnose_weights <- function(weights, label = "weights") {
    # Validate weights first
    validate_weights(weights, context = label, allow_na = TRUE)

    weights_clean <- weights[is.finite(weights) & !is.na(weights) & weights > 0]
    if (length(weights_clean) == 0) {
        return(tibble::tibble(
            method = label,
            n = 0L,
            mean = NA_real_,
            sd = NA_real_,
            min = NA_real_,
            q01 = NA_real_,
            q05 = NA_real_,
            q95 = NA_real_,
            q99 = NA_real_,
            max = NA_real_,
            max_min_ratio = NA_real_,
            cv = NA_real_,
            ess = NA_real_,
            pct_above_10 = NA_real_
        ))
    }

    ess_val <- (sum(weights_clean)^2) / sum(weights_clean^2)

    res <- tibble::tibble(
        method = label,
        n = length(weights_clean),
        mean = mean(weights_clean),
        sd = stats::sd(weights_clean),
        min = min(weights_clean),
        q01 = stats::quantile(weights_clean, 0.01)[[1]],
        q05 = stats::quantile(weights_clean, 0.05)[[1]],
        q95 = stats::quantile(weights_clean, 0.95)[[1]],
        q99 = stats::quantile(weights_clean, 0.99)[[1]],
        max = max(weights_clean),
        max_min_ratio = max(weights_clean) / min(weights_clean),
        cv = stats::sd(weights_clean) / mean(weights_clean),
        ess = ess_val,
        pct_above_10 = mean(weights_clean > 10) * 100
    )
    class(res) <- c("mlpscore_weight_diag", class(res))
    res
}

#' Validate Weight Vector Safety
#'
#' Validates that weights are numeric, non-negative, non-infinite, and not all zero.
#'
#' @param weights numeric vector of weights.
#' @param context character, description of the weights vector.
#' @param allow_na logical, whether missing values are allowed.
#' @param allow_infinite logical, whether infinite values are allowed.
#' @return The weights vector (invisibly) if valid.
#' @export
validate_weights <- function(
    weights,
    context = "weights",
    allow_na = FALSE,
    allow_infinite = FALSE
) {
    if (!is.numeric(weights)) {
        stop(paste0(context, " must be numeric"))
    }
    if (any(weights < 0, na.rm = TRUE)) {
        n_neg <- sum(weights < 0, na.rm = TRUE)
        stop(sprintf("%s contain %d negative values", context, n_neg))
    }
    if (!allow_infinite && any(is.infinite(weights))) {
        stop(paste0(context, " contain infinite values"))
    }
    if (!allow_na && any(is.na(weights))) {
        stop(sprintf("%s contain %d NA values", context, sum(is.na(weights))))
    }
    weights_non_na <- weights[!is.na(weights) & is.finite(weights)]
    if (length(weights_non_na) > 0 && all(weights_non_na == 0)) {
        stop(paste0(context, " are all zero"))
    }
    invisible(weights)
}
