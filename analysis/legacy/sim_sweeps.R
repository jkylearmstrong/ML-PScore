#' Run a scenario sweep across one variable
#'
#' @param base_params initial parameter list
#' @param sweep_var character, name of the variable to sweep (e.g. "rho_uv")
#' @param sweep_values vector of values to sweep over
#' @param level character code, "pt" or "obs"
#' @param seed integer, optional seed for the entire sweep
#' @param chunk_size integer or \code{NULL} (default). Passed to
#'   \code{furrr::furrr_options()} as \code{chunk_size}. Setting this to a
#'   small positive integer (e.g. \code{1}) prevents workers from holding too
#'   many large ML models in memory simultaneously, which is useful for sweeps
#'   that involve XGBoost or Random Forest models.
#'
#' @return A data frame with summarized results for each scenario in the sweep
#' @examples
#' \dontrun{
#' p <- list(num_patients = 30, num_visits = 2, n_cohorts = 2,
#'   rho_uv = 0.2, adherence_intercept = 0)
#' run_scenario_sweep(p, "rho_uv", c(0.1, 0.2), level = "pt")
#' }
#' @export
run_scenario_sweep <- function(base_params, sweep_var, sweep_values, level, seed = 123, chunk_size = NULL) {
    res <- furrr::future_map_dfr(seq_along(sweep_values), function(i) {
        val <- sweep_values[i]
        p <- base_params
        p[[sweep_var]] <- val
        s_seed <- seed + i * 100
        tryCatch({
            dat <- run_simulation(p, seed = s_seed)
            comp_thresh <- as.numeric(p$compliance_threshold %||% 0.80)
            weighted <- estimate_ps_and_weights(dat, level = level, compliance_threshold = comp_thresh, seed = s_seed + 1)
            pops <- get_comparison_populations(weighted, threshold_pt = comp_thresh, threshold_obs = comp_thresh)
            results <- summarize_comparisons(weighted, pops, level = level)
            results[[sweep_var]] <- val
            results
        }, error = function(e) {
            warning("Scenario (", sweep_var, " = ", val, ") failed: ", e$message)
            tibble::tibble()
        })
    }, .options = mlpscore_furrr_options(chunk_size = chunk_size))
    class(res) <- c("mlpscore_sweep", class(res))
    return(res)
}

#' Run replicated scenario scores
#'
#' @param p list of parameters
#' @param n_reps integer, number of replications
#' @param level character code, "pt" or "obs"
#' @param seed_base integer, base seed for the replications
#' @param scenario_params list of custom scenario parameters to attach to the replication results.
#' @param chunk_size integer or \code{NULL} (default). Controls how many tasks
#'   are dispatched to each parallel worker at once. Set to a small positive
#'   integer (e.g. \code{1}) to reduce peak memory usage when fitting large ML
#'   models in parallel.
#'
#' @return A data frame with summarized results for each replication
#' @export
run_replicated_scenario <- function(p, n_reps = 10, level, seed_base = 1, scenario_params = list(), chunk_size = NULL) {
    res <- furrr::future_map_dfr(seq_len(n_reps), function(rep) {
        s <- seed_base + rep
        tryCatch({
            dat <- run_simulation(p, seed = s)
            comp_thresh <- as.numeric(p$compliance_threshold %||% 0.80)
            weighted <- estimate_ps_and_weights(dat, level = level, compliance_threshold = comp_thresh, seed = s + 1)
            pops <- get_comparison_populations(weighted, threshold_pt = comp_thresh, threshold_obs = comp_thresh)
            results <- summarize_comparisons(weighted, pops, level = level)
            results$rep <- rep
            if (length(scenario_params) > 0) {
                for (nm in names(scenario_params)) {
                    results[[nm]] <- scenario_params[[nm]]
                }
            } else {
                scenario_fallback_cols <- c("rho_uv", "adherence_intercept")
                for (fb_col in scenario_fallback_cols) {
                    if (fb_col %in% names(p)) results[[fb_col]] <- p[[fb_col]]
                }
            }
            results
        }, error = function(e) {
            warning("Replication ", rep, " failed: ", e$message)
            tibble::tibble()
        })
    }, .options = mlpscore_furrr_options(chunk_size = chunk_size))
    class(res) <- c("mlpscore_sweep", class(res))
    return(res)
}

#' Compute performance metrics across replications
#'
#' @param replicated_results data frame from run_replicated_scenario
#' @param true_effects named vector of true effects
#' @param z_crit numeric, critical value for coverage intervals.
#' @param df optional degrees of freedom used to compute a t critical value
#' @param method_df optional named list or vector mapping method names to
#'   degrees of freedom for method-specific t critical values.
#'
#' @return A summary data frame with Bias, Variance, RMSE, and Coverage
#' @export
compute_performance_metrics <- function(replicated_results, true_effects, z_crit = NULL, df = NULL, method_df = NULL) {
    missing_terms <- unique(as.character(replicated_results$Term))
    missing_terms <- missing_terms[!missing_terms %in% names(true_effects)]
    if (length(missing_terms) > 0) {
        warning(sprintf("true_effects missing for %d Term(s): %s. Coverage will be NA for these.",
                        length(missing_terms), paste(missing_terms, collapse = ", ")))
    }
    if (is.null(z_crit) && is.null(df) && is.null(method_df)) {
        stop("Provide z_crit, df, or method_df to compute coverage intervals.")
    }
    if (!is.null(method_df) && is.null(names(method_df))) {
        stop("method_df must be a named vector or named list keyed by Method.")
    }
    crit_vals <- if (!is.null(method_df)) {
        method_qt <- vapply(names(method_df), function(m) {
            stats::qt(0.975, df = as.numeric(method_df[[m]]))
        }, numeric(1))
        m_vec <- as.character(replicated_results$Method)
        fallback_val <- if (!is.null(df)) {
            stats::qt(0.975, df = df)
        } else {
            z_crit
        }
        crit_vals_mapped <- unname(method_qt[m_vec])
        crit_vals_mapped[is.na(crit_vals_mapped)] <- fallback_val
        crit_vals_mapped
    } else if (!is.null(df)) {
        stats::qt(0.975, df = df)
    } else {
        z_crit
    }

    has_model_class <- "ModelClass" %in% names(replicated_results)

    replicated_results %>%
        dplyr::mutate(
            Truth = as.numeric(true_effects[as.character(Term)]),
            crit = crit_vals,
            Lower_Bound = Estimate - crit * StdError,
            Upper_Bound = Estimate + crit * StdError,
            Covered = !is.na(Truth) & !is.na(Lower_Bound) & !is.na(Upper_Bound) & (Truth >= Lower_Bound & Truth <= Upper_Bound)
        ) %>%
        dplyr::group_by(Level, Method, Term) %>%
        dplyr::summarize(
            N_Reps = dplyr::n(),
            True_Effect = dplyr::first(Truth),
            Mean_Estimate = mean(Estimate, na.rm = TRUE),
            Bias = mean(Estimate - Truth, na.rm = TRUE),
            Variance = stats::var(Estimate, na.rm = TRUE),
            RMSE = sqrt(mean((Estimate - Truth)^2, na.rm = TRUE)),
            Coverage = mean(Covered, na.rm = TRUE),
            Prop_Mixed = if (has_model_class) mean(.data$ModelClass %in% c("lmerMod", "glmerMod", "merMod"), na.rm = TRUE) else NA_real_,
            Prop_GEE = if (has_model_class) mean(.data$ModelClass == "geeglm", na.rm = TRUE) else NA_real_,
            .groups = "drop"
        )
}

#' Run sensitivity analysis for weight trimming
#'
#' @param weighted_data data frame with weights
#' @param populations list of analytic populations
#' @param level character code
#' @param trim_levels list of quantile bounds
#' @param compliance_threshold numeric compliance threshold used when rebuilding populations
#' @param chunk_size integer or \code{NULL} (default). Controls how many tasks
#'   are dispatched to each parallel worker at once via \code{furrr}.
#'
#' @return A data frame with results across trim levels
#' @export
run_sensitivity_trimming <- function(weighted_data, populations, level,
                                     trim_levels = list(
                                         none = c(0, 1),
                                         moderate = c(0.01, 0.99),
                                         aggressive = c(0.05, 0.95)
                                     ),
                                     compliance_threshold = 0.8,
                                     chunk_size = NULL) {
    for (lbl in names(trim_levels)) {
        b <- trim_levels[[lbl]]
        if (!is.numeric(b) || length(b) != 2 || any(is.na(b)) || any(b < 0) || any(b > 1)) {
            stop("trim_levels bounds must be a length-2 numeric vector in [0, 1]")
        }
        if (b[1] > b[2]) {
            warning(sprintf("trim_levels bounds for '%s' are reversed (c(%s, %s)); they will be sorted.",
                            lbl, b[1], b[2]))
        }
    }
    furrr::future_map_dfr(names(trim_levels), function(label) {
        bounds <- sort(trim_levels[[label]])
        dat_trimmed <- weighted_data

        w_cols <- grep("^w_", names(dat_trimmed), value = TRUE)
        for (w in w_cols) {
            if (all(is.na(dat_trimmed[[w]]))) next
            q <- quantile(dat_trimmed[[w]], bounds, na.rm = TRUE)
            dat_trimmed[[w]] <- pmax(pmin(dat_trimmed[[w]], q[2]), q[1])
        }

        trim_thresh <- compliance_threshold
        pops_trimmed <- get_comparison_populations(
            dat_trimmed,
            threshold_pt = trim_thresh,
            threshold_obs = trim_thresh
        )
        res <- summarize_comparisons(dat_trimmed, pops_trimmed, level = level)
        res$trim_level <- label
        res
    }, .options = mlpscore_furrr_options(chunk_size = chunk_size))
}

#' Run effect size sweep
#'
#' @param base_params initial parameter list
#' @param effect_values vector of values to sweep over for trt2 and trt3
#' @param level character code
#' @param seed integer, optional seed base for reproducibility
#' @param chunk_size integer or \code{NULL} (default). Controls how many tasks
#'   are dispatched to each parallel worker at once via \code{furrr}.
#'
#' @return Results across effect sizes
#' @export
run_effect_size_sweep <- function(base_params, effect_values, level, seed = 123, chunk_size = NULL) {
    res <- furrr::future_map_dfr(seq_along(effect_values), function(i) {
        val <- effect_values[i]
        p <- base_params
        n_coh <- as.integer(p$n_cohorts %||% 3)
        p$trt1_outcome_effect <- as.numeric(p$trt1_outcome_effect %||% 0)
        if (n_coh >= 2) {
            for (coh_idx in 2:n_coh) {
                p[[paste0("trt", coh_idx, "_outcome_effect")]] <- val * (coh_idx - 1)
            }
        }
        s_seed <- as.integer(((abs(as.numeric(seed)) + abs(as.numeric(val)) * 1e6 + i) %% 2147483646) + 1)
        dat <- run_simulation(p, seed = s_seed)
        comp_thresh <- as.numeric(p$compliance_threshold %||% 0.80)
        s_seed_est <- as.integer((s_seed %% 2147483646) + 1)
        weighted <- estimate_ps_and_weights(dat, level = level, compliance_threshold = comp_thresh, seed = s_seed_est)
        pops <- get_comparison_populations(weighted, threshold_pt = comp_thresh, threshold_obs = comp_thresh)
        results <- summarize_comparisons(weighted, pops, level = level)
        results$effect_size <- val
        results
    }, .options = mlpscore_furrr_options(chunk_size = chunk_size))
    class(res) <- c("mlpscore_sweep", class(res))
    res
}

#' Create publication-ready results table
#'
#' @param replicated_results_summary data frame from compute_performance_metrics
#' @param format character, "kable", "gt", or "df"
#'
#' @return A formatted table/data frame
#' @export
make_results_table <- function(replicated_results_summary, format = c("kable", "gt", "df")) {
    format <- match.arg(format)

    if (!"Coverage" %in% names(replicated_results_summary) && "Usage" %in% names(replicated_results_summary)) {
        replicated_results_summary <- replicated_results_summary %>%
            dplyr::mutate(Coverage = Usage)
    }

    required_cols <- c("Level", "Method", "Term", "Bias", "RMSE", "Coverage")
    missing_cols <- setdiff(required_cols, names(replicated_results_summary))
    if (length(missing_cols) > 0) {
        stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
    }

    df <- replicated_results_summary %>%
        dplyr::select(Level, Method, Term, Bias, RMSE, Coverage) %>%
        dplyr::mutate(dplyr::across(c(Bias, RMSE, Coverage), ~ round(., 3)))

    if (format == "kable") {
        return(knitr::kable(df))
    } else if (format == "gt") {
        return(gt::gt(df))
    } else {
        return(df)
    }
}

#' Run a Full Simulation Matrix
#'
#' @param base_params list of base parameters
#' @param sweep_grid data frame containing scenarios to sweep over (can be created by generate_params_grid)
#' @param n_reps integer, number of replications per scenario (default 10)
#' @param level character code, "pt" or "obs"
#' @param seed_base integer, base seed for the sweep (default 12345)
#' @param parallel logical, whether to run in parallel using furrr (default FALSE)
#' @param chunk_size integer or \code{NULL} (default). Controls how many
#'   scenario tasks are dispatched to each parallel worker at once. Set to a
#'   small positive integer (e.g. \code{1}) when fitting ML models (XGBoost,
#'   Random Forest) to avoid parallel workers running out of memory.
#'
#' @return A data frame containing summarized results across all scenarios and replications
#' @export
run_full_simulation_matrix <- function(base_params, sweep_grid, n_reps = 10, level = c("pt", "obs"), seed_base = 12345, parallel = FALSE, chunk_size = NULL) {
    level <- match.arg(level)
    n_scenarios <- if (is.data.frame(sweep_grid)) nrow(sweep_grid) else length(sweep_grid)
    p_prog <- progressr::progressor(steps = n_scenarios * n_reps)

    run_scenario <- function(idx) {
        p_scenario <- get_scenario_params(sweep_grid, idx)
        p <- utils::modifyList(base_params, p_scenario)
        scen_seed <- as.numeric(seed_base) + as.numeric(idx) * 10000
        res_list <- vector("list", n_reps)
        for (rep in seq_len(n_reps)) {
            s <- scen_seed + rep * 100
            rep_res <- tryCatch({
                dat <- run_simulation(p, seed = s)
                comp_thresh <- as.numeric(p$compliance_threshold %||% 0.80)
                weighted <- estimate_ps_and_weights(dat, level = level, compliance_threshold = comp_thresh, seed = s + 1)
                pops <- get_comparison_populations(weighted, threshold_pt = comp_thresh, threshold_obs = comp_thresh)
                results <- summarize_comparisons(weighted, pops, level = level)
                results$rep <- rep
                results$scenario_id <- idx
                for (name in names(p_scenario)) {
                    results[[name]] <- p_scenario[[name]]
                }
                results
            }, error = function(e) {
                warning("Scenario ", idx, " replication ", rep, " failed: ", e$message)
                NULL
            })
            res_list[[rep]] <- rep_res
            p_prog()
        }
        non_null_res <- Filter(Negate(is.null), res_list)
        if (length(non_null_res) == 0) {
            empty_df <- data.frame(
                Method = character(0),
                Term = character(0),
                Estimate = numeric(0),
                StdError = numeric(0),
                Statistic = numeric(0),
                StatName = character(0),
                Level = character(0),
                observed_adherence_rate = numeric(0),
                n_itt = integer(0),
                n_completer = integer(0),
                n_unique_patients_itt = integer(0),
                n_unique_patients_completer = integer(0),
                rep = integer(0),
                scenario_id = integer(0),
                stringsAsFactors = FALSE
            )
            for (name in names(p_scenario)) {
                val <- p_scenario[[name]]
                col_type <- if (is.numeric(val)) {
                    numeric(0)
                } else if (is.logical(val)) {
                    logical(0)
                } else {
                    character(0)
                }
                empty_df[[name]] <- col_type
            }
            return(empty_df)
        } else {
            do.call(rbind, non_null_res)
        }
    }

    if (parallel) {
        validate_parallel_workers(parallel)
        results_df <- furrr::future_map_dfr(seq_len(n_scenarios), function(idx) run_scenario(idx), .options = mlpscore_furrr_options(chunk_size = chunk_size))
    } else {
        results_df <- purrr::map_dfr(seq_len(n_scenarios), function(idx) run_scenario(idx))
    }
    class(results_df) <- c("mlpscore_sweep", class(results_df))
    results_df
}
