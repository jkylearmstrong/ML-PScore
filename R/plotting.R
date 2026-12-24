#' Plot Estimates Helper
#'
#' Shared plotting helper for Figures 1, 2, and 3.
#'
#' @param results_summary summary data frame
#' @param true_effects named vector of true effects
#' @param level_filter character code, "pt" or "obs"
#' @param methods_filter character vector of methods to include
#' @param exclude_itt boolean, whether to exclude ITT method
#' @param title character title
#' @param subtitle character subtitle
#'
#' @return A ggplot object
#' @export
plot_estimates_helper <- function(
    results_summary,
    true_effects,
    level_filter = NULL,
    methods_filter = NULL,
    exclude_itt = FALSE,
    title = "",
    subtitle = ""
) {
    # 1. Defensive Checks
    if (is.null(results_summary) || nrow(results_summary) == 0) {
        return(
            ggplot() +
                annotate(
                    "text",
                    x = 1,
                    y = 1,
                    label = "No data available to plot"
                ) +
                theme_void()
        )
    }
    if (is.null(true_effects) || length(true_effects) == 0) {
        stop("true_effects must be a non-empty named numeric vector.")
    }

    df <- results_summary

    # Filter by level
    if (!is.null(level_filter)) {
        df <- df %>% dplyr::filter(Level == level_filter)
    }

    # Filter methods
    if (!is.null(methods_filter)) {
        df <- df %>% dplyr::filter(Method %in% methods_filter)
    }
    if (exclude_itt) {
        df <- df %>% dplyr::filter(Method != "ITT")
    }

    if (nrow(df) == 0) {
        return(
            ggplot() +
                annotate(
                    "text",
                    x = 1,
                    y = 1,
                    label = "No matching data available after filtering"
                ) +
                theme_void()
        )
    }

    # Clean term names and map true effects defensively
    df <- df %>%
        dplyr::mutate(
            Term_clean = as.character(Term),
            Truth = true_effects[Term_clean]
        )

    # Task 20: Drop rows with missing true effects instead of zeroing them out
    if (any(is.na(df$Truth))) {
        warning(
            "Some terms do not have corresponding values in true_effects; those rows will be omitted."
        )
        df <- df[!is.na(df$Truth), ]
    }

    if (nrow(df) == 0) {
        return(
            ggplot() +
                annotate(
                    "text",
                    x = 1,
                    y = 1,
                    label = "No matching data after true_effects filtering"
                ) +
                theme_void()
        )
    }

    if (length(unique(df$Method)) > 20) {
        warning(
            "More than 20 methods present; Okabe-Ito palette will recycle colors."
        )
    }

    # Task 16a: Use dplyr::distinct(Term, Truth) as the vline data layer to
    # prevent duplicate overlapping vlines when multiple rows share the same
    # Term+Truth combination (which is the common case in sweep results).
    vline_data <- dplyr::distinct(df, Term_clean, Truth)
    crit_val <- if (
        "Statistic" %in%
            names(df) &&
            all(df$StatName == "t-value", na.rm = TRUE)
    ) {
        stats::qt(0.975, df = pmax(1, df$n_itt %||% 100 - 2))
    } else {
        stats::qnorm(0.975)
    }
    ggplot(df, aes(x = Estimate, y = Method, color = Term)) +
        geom_point(position = position_dodge(width = 0.5)) +
        geom_errorbar(
            aes(
                xmin = Estimate - crit_val * StdError,
                xmax = Estimate + crit_val * StdError
            ),
            width = 0.2,
            position = position_dodge(width = 0.5)
        ) +
        geom_vline(
            data = vline_data,
            aes(xintercept = Truth, color = Term_clean),
            linetype = "dashed",
            alpha = 0.5
        ) +
        scale_color_okabe_ito() +
        labs(title = title, subtitle = subtitle) +
        theme_minimal()
}

#' Plot ITT vs. PS Estimators at Patient Level
#'
#' @param results_summary summary data frame with Estimate, StdError, Method, Level, Term
#' @param true_effects named vector of true effects
#' @export
plot_itt_vs_ps_pt <- function(results_summary, true_effects) {
    plot_estimates_helper(
        results_summary = results_summary,
        true_effects = true_effects,
        level_filter = "pt",
        methods_filter = c(
            "ITT",
            "PS_glm",
            "PS_gbm",
            "PS_xgb",
            "PS_rf",
            "PS_baseline",
            "PS_twang"
        ),
        title = "ITT vs. PS(pt) Methods",
        subtitle = "Dilution bias correction at patient level"
    )
}

#' Plot PP vs. PS Estimators at Patient Level
#'
#' @param results_summary summary data frame
#' @param true_effects named vector of true effects
#' @export
plot_pp_vs_ps_pt <- function(results_summary, true_effects) {
    plot_estimates_helper(
        results_summary = results_summary,
        true_effects = true_effects,
        level_filter = "pt",
        exclude_itt = TRUE,
        title = "PP(pt) vs. PS(pt) Methods",
        subtitle = "Selection bias adjustment at patient level"
    )
}

#' Plot PP vs. PS Estimators at Observation Level
#'
#' @param results_summary summary data frame
#' @param true_effects named vector of true effects
#' @export
plot_pp_vs_ps_obs <- function(results_summary, true_effects) {
    plot_estimates_helper(
        results_summary = results_summary,
        true_effects = true_effects,
        level_filter = "obs",
        exclude_itt = TRUE,
        title = "PP(obs) vs. PS(obs) Methods",
        subtitle = "Selection bias adjustment at observation level"
    )
}

#' Plot Bias Across Scenarios (Generic for Fig 4, 5, 6, 7)
#'
#' @param all_results bound results from tar_combine
#' @param true_effects named vector of true effects (e.g., c(Treatment_2 = 0.2, Treatment_3 = 0.5))
#' @param x_var variable for x-axis (e.g., "rho_uv" or "observed_adherence_rate")
#' @param facet_var variable to facet by (e.g., "Term")
#' @export
plot_bias_sweep <- function(
    all_results,
    true_effects,
    x_var,
    facet_var = "Term"
) {
    # 1. Defensive Checks
    if (is.null(all_results) || nrow(all_results) == 0) {
        return(
            ggplot() +
                annotate(
                    "text",
                    x = 1,
                    y = 1,
                    label = "No data available to plot"
                ) +
                theme_void()
        )
    }
    if (is.null(true_effects) || length(true_effects) == 0) {
        stop("true_effects must be a non-empty named numeric vector.")
    }
    if (!x_var %in% names(all_results)) {
        stop(sprintf("x_var '%s' not found in all_results.", x_var))
    }
    if (!is.numeric(all_results[[x_var]])) {
        stop(sprintf(
            "x_var '%s' must be numeric for line plot; got %s.",
            x_var,
            class(all_results[[x_var]])[1]
        ))
    }

    # Clean term names and calculate bias: Estimate - Truth
    df <- all_results %>%
        dplyr::mutate(
            Term_clean = as.character(Term),
            Truth = true_effects[Term_clean],
            Bias = Estimate - Truth
        )

    # Task 20: Drop rows with missing true effects instead of zeroing them out
    if (any(is.na(df$Truth))) {
        warning(
            "Some terms in results do not have corresponding values in true_effects; those rows will be omitted."
        )
        df <- df[!is.na(df$Truth), ]
        if (nrow(df) == 0) {
            return(
                ggplot() +
                    annotate(
                        "text",
                        x = 1,
                        y = 1,
                        label = "No data after true_effects filtering"
                    ) +
                    theme_void()
            )
        }
        df$Bias <- df$Estimate - df$Truth
    }

    # Task 16b: Guard against all-NA Bias (e.g., when no terms match true_effects)
    if (all(is.na(df$Bias))) {
        return(
            ggplot() +
                annotate(
                    "text",
                    x = 1,
                    y = 1,
                    label = "No bias computable: all true_effects terms are missing"
                ) +
                theme_void()
        )
    }

    # Task 21: Sort by x_var within each Method to prevent zigzag lines
    df <- df %>% dplyr::arrange(Method, !!rlang::sym(x_var))

    ggplot(df, aes(x = !!rlang::sym(x_var), y = Bias, color = Method)) +
        geom_line() +
        geom_point() +
        facet_wrap(vars(!!rlang::sym(facet_var)), scales = "free_y") +
        geom_hline(yintercept = 0, linetype = "dashed", alpha = 0.5) +
        scale_color_okabe_ito() +
        theme_minimal() +
        labs(
            title = paste("Bias Across", x_var),
            y = "Bias (Estimate - Truth)"
        )
}

#' Plot PS Diagnostics (Love plot, Overlap, ESS)
#'
#' @param diagnostics list from calculate_ps_diagnostics
#' @param type character, "love", "overlap", or "ess"
#' @export
plot_ps_diagnostics <- function(
    diagnostics,
    type = c("love", "overlap", "ess")
) {
    type <- match.arg(type)

    if (is.null(diagnostics)) {
        return(
            ggplot() +
                annotate(
                    "text",
                    x = 1,
                    y = 1,
                    label = "No diagnostics available to plot"
                ) +
                theme_void()
        )
    }

    if (type == "love") {
        if (is.null(diagnostics$SMD) || nrow(diagnostics$SMD) == 0) {
            return(
                ggplot() +
                    annotate(
                        "text",
                        x = 1,
                        y = 1,
                        label = "No SMD data available"
                    ) +
                    theme_void()
            )
        }
        df_smd <- diagnostics$SMD %>%
            tidyr::pivot_longer(
                cols = -Variable,
                names_to = "Method",
                values_to = "SMD"
            )

        ggplot(df_smd, aes(x = SMD, y = Variable, color = Method)) +
            geom_point() +
            geom_vline(xintercept = 0, linetype = "dashed") +
            geom_vline(
                xintercept = c(-0.1, 0.1),
                linetype = "dotted",
                color = "red"
            ) +
            scale_color_okabe_ito() +
            theme_minimal() +
            labs(title = "Love Plot: Covariate Balance (SMD)")
    } else if (type == "overlap") {
        if (is.null(diagnostics$Overlap) || nrow(diagnostics$Overlap) == 0) {
            return(
                ggplot() +
                    annotate(
                        "text",
                        x = 1,
                        y = 1,
                        label = "No overlap data available"
                    ) +
                    theme_void()
            )
        }

        # Task P2-11: Group variance check by Method
        var_by_method <- diagnostics$Overlap %>%
            dplyr::group_by(Method) %>%
            dplyr::summarize(v = stats::var(PS, na.rm = TRUE), .groups = "drop")

        const_methods <- var_by_method$Method[which(
            is.na(var_by_method$v) | var_by_method$v == 0
        )]

        p <- ggplot(
            diagnostics$Overlap,
            aes(x = PS, fill = factor(Compliant))
        ) +
            facet_wrap(~Method, scales = "free_y") +
            scale_fill_okabe_ito() +
            theme_minimal() +
            labs(
                title = "Propensity Score Overlap by Method",
                fill = overlap_group_label(diagnostics),
                x = "Propensity Score"
            )

        if (
            nrow(
                diagnostics$Overlap %>%
                    dplyr::filter(!Method %in% const_methods)
            ) >
                0
        ) {
            p <- p +
                geom_density(
                    data = diagnostics$Overlap %>%
                        dplyr::filter(!Method %in% const_methods),
                    alpha = 0.5
                )
        }

        if (length(const_methods) > 0) {
            # Task 23: Use distinct to avoid N overlapping vlines for constant-PS methods
            # Task 16c: Use color in geom_vline without adding a second discrete colour scale
            # (which would conflict with scale_fill_okabe_ito already applied above).
            # Instead, map Compliant to linetype and use explicit colors from the palette.
            const_summary <- diagnostics$Overlap %>%
                dplyr::filter(Method %in% const_methods) %>%
                dplyr::distinct(Method, Compliant, PS)
            p <- p +
                geom_vline(
                    data = const_summary,
                    aes(xintercept = PS, linetype = factor(Compliant)),
                    color = "black",
                    linewidth = 1
                ) +
                labs(linetype = overlap_group_label(diagnostics))
        }
        return(p)
    } else if (type == "ess") {
        if (is.null(diagnostics$ESS) || nrow(diagnostics$ESS) == 0) {
            return(
                ggplot() +
                    annotate(
                        "text",
                        x = 1,
                        y = 1,
                        label = "No ESS data available"
                    ) +
                    theme_void()
            )
        }
        ggplot(diagnostics$ESS, aes(x = ESS, y = Method, fill = Method)) +
            geom_col() +
            scale_fill_okabe_ito() +
            theme_minimal() +
            labs(title = "Effective Sample Size (ESS) by Method")
    }
}

# Legend title for the groups in diagnostics$Overlap
overlap_group_label <- function(diagnostics) {
    attr(diagnostics$Overlap, "group_label") %||% "Compliant"
}

#' Plot PS model calibration
#'
#' @param cal_data data frame from get_calibration_data
#' @param title character title
#' @export
plot_calibration <- function(cal_data, title = "PS Model Calibration") {
    if (is.null(cal_data) || nrow(cal_data) == 0) {
        return(
            ggplot() +
                annotate(
                    "text",
                    x = 1,
                    y = 1,
                    label = "No calibration data available to plot"
                ) +
                theme_void()
        )
    }
    for (col in c("mean_pred", "observed_rate")) {
        if (!(col %in% names(cal_data))) {
            stop(sprintf("cal_data must have column '%s'.", col))
        }
        vals <- cal_data[[col]]
        if (any(vals < 0 | vals > 1, na.rm = TRUE)) {
            warning(sprintf(
                "Column '%s' has values outside [0, 1]; plot may be misleading.",
                col
            ))
        }
    }

    # Task 22: Sort by mean_pred to prevent zigzag lines
    cal_data <- cal_data %>% dplyr::arrange(mean_pred)

    ggplot(cal_data, aes(x = mean_pred, y = observed_rate)) +
        geom_point() +
        geom_line() +
        geom_abline(intercept = 0, slope = 1, linetype = "dashed") +
        coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
        theme_minimal() +
        labs(
            title = title,
            x = "Mean Predicted PS",
            y = "Observed Compliance Rate"
        )
}

#' Export figures to a directory
#'
#' @param fig_list list of ggplot objects
#' @param names_list list of filenames (without extension)
#' @param dir character directory path (default "figures")
#' @param format character, one of "pdf", "png", "jpg", "jpeg", "svg" (default "pdf")
#' @param dpi numeric DPI (default 300)
#' @param width numeric width (default 8)
#' @param height numeric height (default 6)
#' @return A tibble with columns Name, Path, and Status
#' @export
export_figures <- function(
    fig_list,
    names_list,
    dir = "figures",
    format = c("pdf", "png", "jpg", "jpeg", "svg"),
    dpi = 300,
    width = 8,
    height = 6
) {
    format <- match.arg(format)
    # Task 36: Normalize "jpg" to "jpeg" for consistent ggsave behavior
    if (format == "jpg") {
        format <- "jpeg"
    }
    if (!is.numeric(dpi) || length(dpi) != 1 || dpi <= 0) {
        stop("dpi must be a single positive number.")
    }
    if (!is.numeric(width) || length(width) != 1 || width <= 0) {
        stop("width must be a single positive number.")
    }
    if (!is.numeric(height) || length(height) != 1 || height <= 0) {
        stop("height must be a single positive number.")
    }
    if (is.null(fig_list) || is.null(names_list)) {
        stop("fig_list and names_list cannot be NULL.")
    }
    if (length(fig_list) != length(names_list)) {
        stop("fig_list and names_list must have the same length.")
    }

    # Initialize output data frame
    res_df <- data.frame(
        Name = character(0),
        Path = character(0),
        Status = character(0),
        stringsAsFactors = FALSE
    )

    if (length(fig_list) == 0) {
        warning("fig_list is empty; nothing to export.")
        return(tibble::as_tibble(res_df))
    }

    if (!dir.exists(dir)) {
        dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    }

    results <- lapply(seq_along(fig_list), function(i) {
        fig <- fig_list[[i]]
        name <- names_list[[i]]
        path <- file.path(dir, paste0(name, ".", format))

        status <- "success"
        tryCatch(
            {
                ggplot2::ggsave(
                    path,
                    plot = fig,
                    device = format,
                    dpi = dpi,
                    width = width,
                    height = height
                )
            },
            error = function(e) {
                status <<- "failed"
                warning(
                    "Failed to save figure '",
                    name,
                    "' to '",
                    path,
                    "': ",
                    e$message
                )
            }
        )

        data.frame(
            Name = name,
            Path = path,
            Status = status,
            stringsAsFactors = FALSE
        )
    })

    res_df <- do.call(rbind, results)
    return(tibble::as_tibble(res_df))
}

# --- S3 Plot Generics ---

#' Plot method for mlpscore_diagnostics
#'
#' @param x object of class mlpscore_diagnostics
#' @param type character, "love", "overlap", or "ess"
#' @param ... other arguments passed to plot_ps_diagnostics
#' @export
plot.mlpscore_diagnostics <- function(
    x,
    type = c("love", "overlap", "ess"),
    ...
) {
    type <- match.arg(type)
    plot_ps_diagnostics(x, type = type, ...)
}

#' Plot method for mlpscore_calibration
#'
#' @param x object of class mlpscore_calibration
#' @param title character title for calibration plot
#' @param ... other arguments passed to plot_calibration
#' @export
plot.mlpscore_calibration <- function(x, title = "PS Model Calibration", ...) {
    plot_calibration(x, title = title, ...)
}

#' Plot method for mlpscore_sweep
#'
#' @param x object of class mlpscore_sweep
#' @param true_effects named vector of true effects
#' @param x_var variable for x-axis
#' @param facet_var variable to facet by
#' @param ... other arguments passed to plot_bias_sweep
#' @export
plot.mlpscore_sweep <- function(
    x,
    true_effects = NULL,
    x_var = NULL,
    facet_var = "Term",
    ...
) {
    if (is.null(true_effects)) {
        true_effects <- attr(x, "true_effects")
        if (is.null(true_effects)) {
            # Task 35: If no true effects available, return annotated plot instead of zeroing
            return(
                ggplot() +
                    ggplot2::annotate(
                        "text",
                        x = 0,
                        y = 0,
                        label = "Truth unknown \u2014 bias cannot be computed",
                        color = "red",
                        size = 5
                    ) +
                    theme_void()
            )
        }
    }

    if (is.null(x_var)) {
        if ("rho_uv" %in% names(x)) {
            x_var <- "rho_uv"
        } else if ("observed_adherence_rate" %in% names(x)) {
            x_var <- "observed_adherence_rate"
        } else {
            excl <- c(
                "Estimate",
                "StdError",
                "Statistic",
                "observed_adherence_rate",
                "rho_uv"
            )
            cand <- setdiff(names(x), excl)
            numeric_cols <- sapply(x[cand], is.numeric)
            if (any(numeric_cols)) {
                x_var <- names(numeric_cols)[which(numeric_cols)[1]]
            } else {
                x_var <- names(x)[1]
            }
        }
    }

    plot_bias_sweep(
        x,
        true_effects = true_effects,
        x_var = x_var,
        facet_var = facet_var,
        ...
    )
}

#' Plot Bias vs Confounding Strength at Patient Level
#'
#' @param results_summary sweep results data frame
#' @param true_effects named vector of true effects
#' @export
plot_bias_vs_confounding_pt <- function(results_summary, true_effects) {
    plot_bias_sweep_filtered(
        results_summary,
        true_effects,
        x_var = "rho_uv",
        level = "pt",
        suffix = "Pt Level"
    )
}

#' Plot Bias vs Confounding Strength at Observation Level
#'
#' @param results_summary sweep results data frame
#' @param true_effects named vector of true effects
#' @export
plot_bias_vs_confounding_obs <- function(results_summary, true_effects) {
    plot_bias_sweep_filtered(
        results_summary,
        true_effects,
        x_var = "rho_uv",
        level = "obs",
        suffix = "Obs Level"
    )
}

#' Plot Bias vs Observed Adherence Rate at Patient Level
#'
#' @param results_summary sweep results data frame
#' @param true_effects named vector of true effects
#' @export
plot_bias_vs_adherence_pt <- function(results_summary, true_effects) {
    plot_bias_sweep_filtered(
        results_summary,
        true_effects,
        x_var = "observed_adherence_rate",
        level = "pt",
        suffix = "Pt Level",
        x_lab = "Observed Adherence Rate"
    )
}

#' Plot Bias vs Observed Adherence Rate at Observation Level
#'
#' @param results_summary sweep results data frame
#' @param true_effects named vector of true effects
#' @export
plot_bias_vs_adherence_obs <- function(results_summary, true_effects) {
    plot_bias_sweep_filtered(
        results_summary,
        true_effects,
        x_var = "observed_adherence_rate",
        level = "obs",
        suffix = "Obs Level",
        x_lab = "Observed Adherence Rate"
    )
}

plot_bias_sweep_filtered <- function(
    results_summary,
    true_effects,
    x_var,
    level,
    suffix,
    x_lab = NULL
) {
    if ("Level" %in% names(results_summary)) {
        results_summary <- dplyr::filter(results_summary, Level == level)
    }
    p <- plot_bias_sweep(results_summary, true_effects, x_var = x_var)
    nice_x <- if (!is.null(x_lab)) {
        x_lab
    } else {
        gsub("_", " ", tools::toTitleCase(gsub("^observed_", "", x_var)))
    }
    p + labs(title = paste0("Bias vs ", nice_x, " (", suffix, ")"), x = x_lab)
}

#' Generate calibration curves for multiple methods
#'
#' @param cal_data data frame from get_calibration_data_multi
#' @param title character title
#' @export
plot_calibration_multi <- function(
    cal_data,
    title = "PS Model Calibration by Method"
) {
    if (is.null(cal_data) || nrow(cal_data) == 0) {
        return(
            ggplot() +
                annotate(
                    "text",
                    x = 1,
                    y = 1,
                    label = "No calibration data available to plot"
                ) +
                theme_void()
        )
    }

    # Task 22: Sort by mean_pred to prevent zigzag lines
    cal_data <- cal_data %>% dplyr::arrange(Method, mean_pred)

    ggplot(cal_data, aes(x = mean_pred, y = observed_rate, color = Method)) +
        geom_point() +
        geom_line() +
        geom_abline(intercept = 0, slope = 1, linetype = "dashed") +
        facet_wrap(~Method) +
        scale_color_okabe_ito() +
        theme_minimal() +
        labs(
            title = title,
            x = "Mean Predicted PS",
            y = "Observed Compliance Rate"
        )
}

#' Plot method for mlpscore_calibration_multi
#'
#' @param x object of class mlpscore_calibration_multi
#' @param title character title for calibration plot
#' @param ... other arguments passed to plot_calibration_multi
#' @export
plot.mlpscore_calibration_multi <- function(
    x,
    title = "PS Model Calibration by Method",
    ...
) {
    plot_calibration_multi(x, title = title, ...)
}

#' Make All Figures (1 through 7)
#'
#' @param all_results data frame with simulation sweep results
#' @param true_effects named vector of true effects
#' @export
make_all_figures <- function(all_results, true_effects) {
    res_pt <- all_results %>% dplyr::filter(Level == "pt")
    res_obs <- all_results %>% dplyr::filter(Level == "obs")

    # Representative scenario for Fig 1-3: rho_uv = 0.5, adherence_intercept = 0
    # Task 5: Use near() for robust floating-point comparison
    rep_res <- all_results %>%
        dplyr::filter(
            dplyr::near(rho_uv, 0.5, tol = 1e-3),
            dplyr::near(adherence_intercept, 0, tol = 1e-3)
        )
    if (nrow(rep_res) == 0) {
        # Fallback to first scenario; notify user which scenario is used
        u_rho <- unique(all_results$rho_uv)
        u_int <- unique(all_results$adherence_intercept)
        message(
            "No scenario with rho_uv == 0.5 and adherence_intercept == 0 found. ",
            "Falling back to rho_uv = ",
            u_rho[1],
            ", adherence_intercept = ",
            u_int[1],
            "."
        )
        rep_res <- all_results %>%
            dplyr::filter(
                dplyr::near(rho_uv, u_rho[1]),
                dplyr::near(adherence_intercept, u_int[1])
            )
    }

    list(
        # Task 16d: Wrap each plot call so that empty-data fallbacks are visible to the user.
        fig1 = {
            d <- rep_res %>% dplyr::filter(Level == "pt")
            if (nrow(d) == 0) {
                message(
                    "make_all_figures: no pt-level data in representative scenario for fig1; returning placeholder."
                )
            }
            plot_itt_vs_ps_pt(d, true_effects)
        },
        fig2 = {
            d <- rep_res %>% dplyr::filter(Level == "pt")
            if (nrow(d) == 0) {
                message(
                    "make_all_figures: no pt-level data in representative scenario for fig2; returning placeholder."
                )
            }
            plot_pp_vs_ps_pt(d, true_effects)
        },
        fig3 = {
            d <- rep_res %>% dplyr::filter(Level == "obs")
            if (nrow(d) == 0) {
                message(
                    "make_all_figures: no obs-level data in representative scenario for fig3; returning placeholder."
                )
            }
            plot_pp_vs_ps_obs(d, true_effects)
        },
        fig4 = plot_bias_vs_confounding_pt(res_pt, true_effects),
        fig5 = plot_bias_vs_confounding_obs(res_obs, true_effects),
        fig6 = plot_bias_vs_adherence_pt(res_pt, true_effects),
        fig7 = plot_bias_vs_adherence_obs(res_obs, true_effects)
    )
}

#' Okabe-Ito Colorblind-Safe Palette Values
#' @export
okabe_ito_palette <- c(
    "#E69F00",
    "#56B4E9",
    "#009E73",
    "#F0E442",
    "#0072B2",
    "#D55E00",
    "#CC79A7",
    "#000000",
    "#999999"
)

#' Okabe-Ito Colorblind-Safe Color Scale
#'
#' Supports >9 methods by interpolating the 9-color Okabe-Ito palette via
#' colorRampPalette. The first 9 values match the standard Okabe-Ito colors.
#' @param ... arguments passed to ggplot2::discrete_scale
#' @export
scale_color_okabe_ito <- function(...) {
    pal_func <- function(n) {
        if (n <= 9) {
            okabe_ito_palette[1:n]
        } else if (n <= 20) {
            grDevices::colorRampPalette(okabe_ito_palette)(n)
        } else {
            warning(
                "More than 20 methods present; Okabe-Ito palette will recycle colors."
            )
            pal <- grDevices::colorRampPalette(okabe_ito_palette)(20)
            rep_len(pal, n)
        }
    }
    ggplot2::discrete_scale(aesthetics = "colour", palette = pal_func, ...)
}

#' Okabe-Ito Colorblind-Safe Fill Scale
#'
#' Supports >9 methods by interpolating the 9-color Okabe-Ito palette via
#' colorRampPalette. The first 9 values match the standard Okabe-Ito colors.
#' @param ... arguments passed to ggplot2::discrete_scale
#' @export
scale_fill_okabe_ito <- function(...) {
    pal_func <- function(n) {
        if (n <= 9) {
            okabe_ito_palette[1:n]
        } else if (n <= 20) {
            grDevices::colorRampPalette(okabe_ito_palette)(n)
        } else {
            warning(
                "More than 20 methods present; Okabe-Ito palette will recycle colors."
            )
            pal <- grDevices::colorRampPalette(okabe_ito_palette)(20)
            rep_len(pal, n)
        }
    }
    ggplot2::discrete_scale(aesthetics = "fill", palette = pal_func, ...)
}

#' Print method for mlpscore_diagnostics
#' @param x object of class mlpscore_diagnostics
#' @param ... unused
#' @keywords internal
#' @export
print.mlpscore_diagnostics <- function(x, ...) {
    cat("MLPScore Diagnostics Object\n")
    cat("----------------------------\n")
    if (!is.null(x$SMD)) {
        cat("Balanced Covariates (SMD):\n")
        print(utils::head(x$SMD))
    }
    if (!is.null(x$ESS)) {
        cat("\nEffective Sample Sizes (ESS):\n")
        print(x$ESS)
    }
    if (!is.null(x$Overlap)) {
        cat("\nOverlap summary (PS range by method):\n")
        ov <- x$Overlap %>%
            dplyr::group_by(Method) %>%
            dplyr::summarize(
                min = min(PS, na.rm = TRUE),
                max = max(PS, na.rm = TRUE),
                n = dplyr::n(),
                .groups = "drop"
            )
        print(ov)
    }
    invisible(x)
}

#' Print method for mlpscore_calibration
#' @param x object of class mlpscore_calibration
#' @param ... unused
#' @keywords internal
#' @export
print.mlpscore_calibration <- function(x, ...) {
    cat("MLPScore Calibration Object\n")
    cat("---------------------------\n")
    print(utils::head(as.data.frame(x)))
    invisible(x)
}

#' Print method for mlpscore_calibration_multi
#' @param x object of class mlpscore_calibration_multi
#' @param ... unused
#' @keywords internal
#' @export
print.mlpscore_calibration_multi <- function(x, ...) {
    cat("MLPScore Multi-Method Calibration Object\n")
    cat("----------------------------------------\n")
    print(utils::head(as.data.frame(x)))
    invisible(x)
}

#' Print method for mlpscore_sweep
#' @param x object of class mlpscore_sweep
#' @param ... unused
#' @keywords internal
#' @export
print.mlpscore_sweep <- function(x, ...) {
    cat("MLPScore Simulation Sweep Object\n")
    cat("--------------------------------\n")
    cat("Total rows:", nrow(x), "\n")
    cat("Unique methods:", paste(unique(x$Method), collapse = ", "), "\n")
    cat("Unique terms:", paste(unique(x$Term), collapse = ", "), "\n")
    cat("Preview:\n")
    print(utils::head(as.data.frame(x)))
    invisible(x)
}

#' Print method for mlpscore_result
#'
#' @param x object of class mlpscore_result
#' @param ... unused
#' @keywords internal
#' @export
print.mlpscore_result <- function(x, ...) {
    validate_mlpscore_result(x)
    cat("MLPScore Result Object (data.frame subclass)\n")
    cat("=========================================\n")
    cat(sprintf(
        "Analysis level:      %s\n",
        attr(x, "weighting_level") %||% "unknown"
    ))
    cat(sprintf(
        "Propensity target:   %s\n",
        attr(x, "ps_target") %||% "unknown"
    ))
    cat(sprintf(
        "Estimand label:      %s\n",
        attr(x, "estimand_label") %||% "unknown"
    ))
    cat(sprintf("Observations:        %d\n", nrow(x)))

    clipping <- attr(x, "clipping_info")
    if (!is.null(clipping) && length(clipping) > 0) {
        cat("\nPropensity Score Clipping Rates:\n")
        df_clip <- do.call(
            rbind,
            lapply(names(clipping), function(col) {
                info <- clipping[[col]]
                data.frame(
                    Method = col,
                    Clipped_Low = sprintf(
                        "%d (%.2f%%)",
                        info$clipped_low,
                        info$rate_low * 100
                    ),
                    Clipped_High = sprintf(
                        "%d (%.2f%%)",
                        info$clipped_high,
                        info$rate_high * 100
                    ),
                    stringsAsFactors = FALSE
                )
            })
        )
        print(df_clip, row.names = FALSE)
    }

    weight_cols <- grep("^w_", names(x), value = TRUE)
    if (length(weight_cols) > 0) {
        cat("\nWeight Distribution Diagnostics:\n")
        df_w <- do.call(
            rbind,
            lapply(weight_cols, function(w) {
                weights <- x[[w]]
                weights <- weights[is.finite(weights)]
                if (length(weights) == 0 || sum(weights) == 0) {
                    return(data.frame(
                        Weight = w,
                        Min = NA_real_,
                        Max = NA_real_,
                        Mean = NA_real_,
                        ESS = NA_real_
                    ))
                }
                ess <- (sum(weights)^2) / sum(weights^2)
                data.frame(
                    Weight = w,
                    Min = round(min(weights), 3),
                    Max = round(max(weights), 3),
                    Mean = round(mean(weights), 3),
                    ESS = round(ess, 1),
                    stringsAsFactors = FALSE
                )
            })
        )
        print(df_w, row.names = FALSE)
    }

    trimming <- attr(x, "trim_info")
    if (!is.null(trimming) && length(trimming) > 0) {
        cat("\nWeight Trimming / Truncation Rates:\n")
        df_trim <- do.call(
            rbind,
            lapply(names(trimming), function(col) {
                info <- trimming[[col]]
                data.frame(
                    Weight = col,
                    Trimmed_Low = sprintf(
                        "%d (%.2f%%)",
                        info$trimmed_low,
                        info$rate_low * 100
                    ),
                    Trimmed_High = sprintf(
                        "%d (%.2f%%)",
                        info$trimmed_high,
                        info$rate_high * 100
                    ),
                    stringsAsFactors = FALSE
                )
            })
        )
        print(df_trim, row.names = FALSE)
    }
    invisible(x)
}

#' Plot method for mlpscore_result
#'
#' @param x object of class mlpscore_result
#' @param type character, "love", "overlap", or "ess"
#' @param var_map list, a mapping of database columns (defaults to default_var_map())
#' @param ... other arguments passed to plot_ps_diagnostics
#' @export
plot.mlpscore_result <- function(
    x,
    type = c("love", "overlap", "ess"),
    var_map = default_var_map(),
    ...
) {
    type <- match.arg(type)
    diags <- calculate_ps_diagnostics(x, var_map = var_map)
    plot_ps_diagnostics(diags, type = type, ...)
}

#' Subsetting method for mlpscore_result
#'
#' @param x object of class mlpscore_result
#' @param i row indexer
#' @param j column indexer
#' @param drop logical, whether to drop dimensions
#' @keywords internal
#' @export
`[.mlpscore_result` <- function(x, i, j, drop = FALSE) {
    attrs <- attributes(x)
    out <- NextMethod("[")
    if (is.data.frame(out)) {
        class(out) <- c("mlpscore_result", class(out))
        for (a in c(
            "outcome_type",
            "true_effects",
            "weighting_level",
            "positivity_check",
            "degenerate_compliance",
            "clipping_info",
            "tuning_info",
            "trim_info",
            "ps_target",
            "estimand_label",
            "var_map",
            "ps_control",
            "compliance_threshold",
            "compliance_visits",
            "source_call"
        )) {
            if (!is.null(attrs[[a]])) {
                attr(out, a) <- attrs[[a]]
            }
        }
        validate_mlpscore_result(out)
    }
    out
}

#' Create Love Plot for SMD Comparison
#'
#' @param diagnostics Output from calculate_ps_diagnostics()
#' @param threshold numeric, SMD threshold line (default 0.1)
#' @param order character, how to order variables: "unweighted" or "max"
#' @return ggplot object
#' @export
plot_love <- function(
    diagnostics,
    threshold = 0.1,
    order = c("unweighted", "max")
) {
    order <- match.arg(order)

    if (is.null(diagnostics$SMD) || nrow(diagnostics$SMD) == 0) {
        return(
            ggplot2::ggplot() +
                ggplot2::annotate(
                    "text",
                    x = 1,
                    y = 1,
                    label = "No SMD data available"
                ) +
                ggplot2::theme_void()
        )
    }

    smd_long <- diagnostics$SMD %>%
        tidyr::pivot_longer(
            cols = -.data$Variable,
            names_to = "Method",
            values_to = "SMD"
        ) %>%
        dplyr::mutate(
            Method = ifelse(
                .data$Method == "Unweighted",
                "Unweighted",
                gsub("^w_", "PS_", .data$Method)
            ),
            abs_SMD = abs(.data$SMD)
        )

    # Order variables by unweighted SMD or max SMD
    if (order == "unweighted") {
        var_order <- smd_long %>%
            dplyr::filter(.data$Method == "Unweighted") %>%
            dplyr::arrange(dplyr::desc(.data$abs_SMD)) %>%
            dplyr::pull(.data$Variable)
    } else {
        var_order <- smd_long %>%
            dplyr::group_by(.data$Variable) %>%
            dplyr::summarize(
                max_smd = max(.data$abs_SMD, na.rm = TRUE),
                .groups = "drop"
            ) %>%
            dplyr::arrange(dplyr::desc(.data$max_smd)) %>%
            dplyr::pull(.data$Variable)
    }

    smd_long <- smd_long %>%
        dplyr::mutate(
            Variable = factor(.data$Variable, levels = unique(var_order))
        )

    ggplot2::ggplot(
        smd_long,
        ggplot2::aes(
            x = .data$abs_SMD,
            y = .data$Variable,
            color = .data$Method
        )
    ) +
        ggplot2::geom_vline(
            xintercept = threshold,
            linetype = "dashed",
            alpha = 0.5
        ) +
        ggplot2::geom_point(position = ggplot2::position_dodge(width = 0.5)) +
        ggplot2::geom_line(position = ggplot2::position_dodge(width = 0.5)) +
        ggplot2::labs(
            x = "Absolute Standardized Mean Difference",
            y = NULL,
            color = "Method",
            title = "Covariate Balance (Love Plot)"
        ) +
        scale_color_okabe_ito() +
        ggplot2::theme_minimal() +
        ggplot2::theme(legend.position = "bottom")
}

#' Plot PS Distribution Overlap by Treatment/Compliance Group
#'
#' @param diagnostics Output from calculate_ps_diagnostics()
#' @param method character, which PS method to plot (optional)
#' @return ggplot object
#' @export
plot_overlap <- function(diagnostics, method = NULL) {
    overlap_data <- diagnostics$Overlap

    if (is.null(overlap_data) || nrow(overlap_data) == 0) {
        return(
            ggplot2::ggplot() +
                ggplot2::annotate(
                    "text",
                    x = 1,
                    y = 1,
                    label = "No overlap data available"
                ) +
                ggplot2::theme_void()
        )
    }

    if (!is.null(method)) {
        overlap_data <- dplyr::filter(overlap_data, Method == method)
    }

    ggplot2::ggplot(
        overlap_data,
        ggplot2::aes(x = PS, fill = factor(Compliant))
    ) +
        ggplot2::geom_histogram(position = "identity", alpha = 0.5, bins = 30) +
        ggplot2::facet_wrap(~Method, scales = "free_x") +
        ggplot2::labs(
            x = "Propensity Score",
            y = "Count",
            fill = overlap_group_label(diagnostics),
            title = "Propensity Score Distribution Overlap"
        ) +
        scale_fill_okabe_ito() +
        ggplot2::theme_minimal()
}
