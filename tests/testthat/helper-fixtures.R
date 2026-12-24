make_minimal_weighted_dat <- function(n = 20, n_visits = 2) {
    set.seed(1)
    dat <- data.frame(
        PatientID = paste0("P", rep(seq_len(n), each = n_visits)),
        VisitNumber = rep(seq_len(n_visits), n),
        Treatment = factor(rep(
            c("Treatment_1", "Treatment_2"),
            length.out = n * n_visits
        )),
        Age = rnorm(n * n_visits, 40, 10),
        GenderRef = factor(rbinom(n * n_visits, 1, 0.5), levels = c(0, 1)),
        DiseaseSeverity = runif(n * n_visits, 1, 10),
        ComorbidityIndex = sample(0:5, n * n_visits, replace = TRUE),
        Adherence = runif(n * n_visits, 0, 1),
        Compliant = factor(rbinom(n * n_visits, 1, 0.6), levels = c(0, 1)),
        ConcurrentMedication = rbinom(n * n_visits, 1, 0.3),
        SymptomScore = rnorm(n * n_visits),
        Outcome = rnorm(n * n_visits, 10, 2),
        ps_glm = runif(n * n_visits, 0.3, 0.7),
        ps_baseline = runif(n * n_visits, 0.3, 0.7),
        ps_gbm = runif(n * n_visits, 0.3, 0.7),
        ps_xgb = runif(n * n_visits, 0.3, 0.7),
        ps_rf = runif(n * n_visits, 0.3, 0.7),
        ps_twang = runif(n * n_visits, 0.3, 0.7),
        w_glm = runif(n * n_visits, 0.5, 2),
        w_baseline = runif(n * n_visits, 0.5, 2),
        w_gbm = runif(n * n_visits, 0.5, 2),
        w_xgb = runif(n * n_visits, 0.5, 2),
        w_rf = runif(n * n_visits, 0.5, 2),
        w_twang = runif(n * n_visits, 0.5, 2),
        p_marg = 0.6
    )
    attr(dat, "outcome_type") <- "continuous"
    attr(dat, "weighting_level") <- "obs"
    dat
}

`%||%` <- function(a, b) if (!is.null(a)) a else b

run_simulation <- function(p, seed = 2026) {
    old_seed <- get(".Random.seed", envir = .GlobalEnv)
    on.exit(
        try(
            assign(".Random.seed", old_seed, envir = .GlobalEnv),
            silent = TRUE
        ),
        add = TRUE
    )
    set.seed(seed)
    num_patients <- as.numeric(p$num_patients %||% 100)
    num_visits <- as.numeric(p$num_visits %||% 3)
    n_coh <- as.numeric(p$n_cohorts %||% 3)

    # Total rows
    N <- num_patients * num_visits

    # Patient level ID and visits
    PatientID <- sprintf("P%04d", rep(seq_len(num_patients), each = num_visits))
    VisitNumber <- rep(seq_len(num_visits), num_patients)

    # Treatment
    Treatment <- factor(rep(
        sample(
            paste0("Treatment_", seq_len(n_coh)),
            num_patients,
            replace = TRUE
        ),
        each = num_visits
    ))

    # Covariates
    Age <- rep(rnorm(num_patients, 50, 10), each = num_visits)
    GenderRef <- factor(rep(
        sample(c("Male", "Female"), num_patients, replace = TRUE),
        each = num_visits
    ))
    DiseaseSeverity <- rep(rnorm(num_patients, 5, 2), each = num_visits)
    ComorbidityIndex <- rep(rpois(num_patients, 1), each = num_visits)

    # Repeated features
    ConcurrentMedication <- rbinom(N, 1, 0.3)
    SymptomScore <- rnorm(N, 10, 3)

    # Adherence
    adh_base <- runif(num_patients, 20, 100)
    adh_rep <- rep(adh_base, each = num_visits)
    for (i in seq_len(n_coh)) {
        shift <- as.numeric(p[[paste0("trt", i, "_adherence_shift")]] %||% 0)
        adh_rep[Treatment == paste0("Treatment_", i)] <- pmax(
            0,
            pmin(
                100,
                adh_rep[Treatment == paste0("Treatment_", i)] + shift * 10
            )
        )
    }
    Adherence <- adh_rep

    # Compliance
    thresh <- as.numeric(p$compliance_threshold %||% 0.8)
    if (thresh < 1.0 && max(Adherence, na.rm = TRUE) > 1.0) {
        Adherence <- Adherence / 100
    }
    Compliant <- factor(as.integer(Adherence >= thresh), levels = c(0, 1))

    # Outcome
    out_base <- rnorm(num_patients, 10, 2)
    out_rep <- rep(out_base, each = num_visits)
    for (i in seq_len(n_coh)) {
        effect <- as.numeric(p[[paste0("trt", i, "_outcome_effect")]] %||% 0)
        out_rep[Treatment == paste0("Treatment_", i)] <- out_rep[
            Treatment == paste0("Treatment_", i)
        ] +
            effect
    }
    Outcome <- out_rep + rnorm(N, 0, 1)

    dat <- data.frame(
        PatientID,
        VisitNumber,
        Treatment,
        Age,
        GenderRef,
        DiseaseSeverity,
        ComorbidityIndex,
        ConcurrentMedication,
        SymptomScore,
        Adherence,
        Compliant,
        Outcome
    )

    # Attach true_effects attribute
    direct_effects <- sapply(seq_len(n_coh), function(i) {
        as.numeric(p[[paste0("trt", i, "_outcome_effect")]] %||% 0)
    })
    names(direct_effects) <- paste0("Treatment_", seq_len(n_coh))
    rel_effects <- direct_effects - direct_effects[1]
    attr(dat, "true_effects") <- rel_effects[-1]
    attr(dat, "truth_method") <- "reference-simulation"

    return(dat)
}

# ---------------------------------------------------------------------------
# Local stubs for simulation functions removed from MLPScore.
# These provide minimal implementations so that existing tests can continue
# to exercise the MLPScore estimation pipeline.  They are NOT exported and
# exist only inside the test environment.
# ---------------------------------------------------------------------------

generate_patient_data_demographic <- function(
    num_patients = 1000,
    seed = 123,
    n_cohorts = 3,
    age_range = c(18, 90),
    gender_levels = c("Male", "Female"),
    treatment_prefix = "Treatment_",
    gender_probs = NULL,
    age_dist = NULL
) {
    if (num_patients < n_cohorts) {
        stop("`num_patients` must be >= `n_cohorts`.")
    }
    if (n_cohorts < 2) {
        stop("`n_cohorts` must be >= 2.")
    }
    if (!is.numeric(num_patients) || num_patients < 1L) {
        stop("`num_patients` must be a positive integer.")
    }
    if (
        !is.numeric(age_range) ||
            length(age_range) != 2L ||
            age_range[1] >= age_range[2]
    ) {
        stop("`age_range` must be length 2 with age_range[1] < age_range[2].")
    }
    if (!is.null(age_dist)) {
        if (
            !is.list(age_dist) ||
                !is.numeric(age_dist$mean) ||
                !is.numeric(age_dist$sd)
        ) {
            stop("`age_dist$mean` and `age_dist$sd` must be numeric.")
        }
        if (age_dist$sd < 0) stop("`age_dist$sd` must be non-negative.")
    }
    if (length(gender_levels) == 0L) {
        stop("`gender_levels` must not be empty.")
    }
    if (any(gender_levels == "")) {
        stop("`gender_levels` must not contain empty strings.")
    }
    if (num_patients == n_cohorts && n_cohorts > 1) {
        # deterministic one-per-cohort
        patient_ids <- paste0("P", sprintf("%04d", seq_len(num_patients)))
        ages <- sample(
            seq.int(age_range[1], age_range[2]),
            num_patients,
            replace = TRUE
        )
        genders <- sample(gender_levels, num_patients, replace = TRUE)
        treatments <- factor(
            paste0(treatment_prefix, seq_len(n_cohorts)),
            levels = paste0(treatment_prefix, seq_len(n_cohorts))
        )
        return(data.frame(
            PatientID = patient_ids,
            Age = ages,
            GenderRef = factor(genders, levels = gender_levels),
            Treatment = treatments,
            stringsAsFactors = FALSE
        ))
    }
    old_seed <- get(".Random.seed", envir = .GlobalEnv)
    on.exit(
        try(
            assign(".Random.seed", old_seed, envir = .GlobalEnv),
            silent = TRUE
        ),
        add = TRUE
    )
    set.seed(seed)
    id_width <- max(4L, nchar(as.character(num_patients)))
    id_fmt <- paste0("P%0", id_width, "d")
    patient_ids <- sprintf(id_fmt, seq_len(num_patients))
    if (!is.null(age_dist)) {
        ages <- round(rnorm(num_patients, age_dist$mean, age_dist$sd))
        ages <- pmax(age_range[1], pmin(age_range[2], ages))
    } else {
        ages <- sample(
            seq.int(age_range[1], age_range[2]),
            num_patients,
            replace = TRUE
        )
    }
    if (!is.null(gender_probs)) {
        genders <- sample(
            gender_levels,
            num_patients,
            replace = TRUE,
            prob = gender_probs
        )
    } else {
        genders <- sample(gender_levels, num_patients, replace = TRUE)
    }
    treatments <- sample(
        paste0(treatment_prefix, seq_len(n_cohorts)),
        num_patients,
        replace = TRUE
    )
    data.frame(
        PatientID = patient_ids,
        Age = ages,
        GenderRef = factor(genders, levels = gender_levels),
        Treatment = factor(
            treatments,
            levels = paste0(treatment_prefix, seq_len(n_cohorts))
        ),
        stringsAsFactors = FALSE
    )
}

generate_patient_data_follow_up <- function(
    patient_data,
    num_visits = 3,
    seed = 123,
    adherence_model = NULL,
    outcome_model = NULL,
    adherence_type = c("binomial", "beta"),
    compliance_threshold = 0.8,
    rho_uv = 0,
    outcome_type = c("continuous", "binary"),
    empirical = FALSE,
    beta_concentration = NULL,
    ...
) {
    adherence_type <- match.arg(adherence_type)
    outcome_type <- match.arg(outcome_type)
    if (compliance_threshold <= 0 || compliance_threshold > 1) {
        stop("`compliance_threshold` must be in (0, 1].")
    }
    if (!is.null(rho_uv) && (abs(rho_uv) > 1)) {
        stop("`rho_uv` must be in [-1, 1].")
    }
    if (!is.null(beta_concentration) && beta_concentration <= 0) {
        stop("`beta_concentration` must be > 0.")
    }
    if (
        !is.null(adherence_model$beta_concentration) &&
            adherence_model$beta_concentration <= 0
    ) {
        stop("`beta_concentration` must be > 0.")
    }
    required_cols <- c("PatientID", "Treatment")
    if (!all(required_cols %in% names(patient_data))) {
        stop(
            "missing required columns: ",
            paste(setdiff(required_cols, names(patient_data)), collapse = ", ")
        )
    }
    empirical_flag <- isTRUE(empirical) || isTRUE(outcome_model$empirical)
    if (empirical_flag && nrow(patient_data) < 3) {
        stop("empirical mode requires at least 3 patients.")
    }

    old_seed <- get(".Random.seed", envir = .GlobalEnv)
    on.exit(
        try(
            assign(".Random.seed", old_seed, envir = .GlobalEnv),
            silent = TRUE
        ),
        add = TRUE
    )
    set.seed(seed)
    n_pts <- nrow(patient_data)
    N <- n_pts * num_visits
    PatientID <- rep(patient_data$PatientID, each = num_visits)
    VisitNumber <- rep(seq_len(num_visits), n_pts)
    Treatment <- rep(patient_data$Treatment, each = num_visits)
    Age <- rep(patient_data$Age, each = num_visits)

    adh <- runif(N, 0.3, 1)
    Compliant <- factor(
        as.integer(adh >= compliance_threshold),
        levels = c(0, 1)
    )
    if (all(Compliant == 0) || all(Compliant == 1)) {
        warning(
            "degenerate compliance level detected in generated follow-up data."
        )
    }

    if (outcome_type == "binary") {
        Outcome <- rbinom(N, 1, 0.5)
    } else {
        Outcome <- rnorm(N, 10, 2)
    }

    out <- data.frame(
        PatientID,
        VisitNumber,
        Treatment,
        Age,
        Adherence = adh,
        Compliant = Compliant,
        Outcome = Outcome,
        stringsAsFactors = FALSE
    )

    # Add optional columns that tests expect
    if ("DiseaseSeverity" %in% names(patient_data)) {
        out$DiseaseSeverity <- rep(
            patient_data$DiseaseSeverity,
            each = num_visits
        )
    }
    if ("ComorbidityIndex" %in% names(patient_data)) {
        out$ComorbidityIndex <- rep(
            patient_data$ComorbidityIndex,
            each = num_visits
        )
    }
    if ("GenderRef" %in% names(patient_data)) {
        out$GenderRef <- rep(patient_data$GenderRef, each = num_visits)
    }
    if ("Gender" %in% names(patient_data)) {
        out$Gender <- rep(patient_data$Gender, each = num_visits)
    }
    if (
        "ConcurrentMedication" %in%
            names(patient_data) &&
            nrow(patient_data) == N
    ) {
        out$ConcurrentMedication <- patient_data$ConcurrentMedication
    } else {
        out$ConcurrentMedication <- rbinom(N, 1, 0.3)
    }
    if ("SymptomScore" %in% names(patient_data) && nrow(patient_data) == N) {
        out$SymptomScore <- patient_data$SymptomScore
    } else {
        out$SymptomScore <- rnorm(N, 10, 3)
    }
    out
}

read_sim_params <- function(file, sheet = NULL, value_col = NULL) {
    if (is.null(value_col)) {
        value_col <- getOption("MLPScore.value_col", "")
    }
    # Use readxl to read; tests mock this
    df <- readxl::read_excel(file, sheet = sheet %||% 1)
    # Find Parameter and Value columns (allowing Description columns)
    pcol <- grep("^[Pp]arameter$", names(df), value = TRUE)
    vcol <- if (nzchar(value_col)) {
        value_col
    } else {
        grep("^[Vv]alue$", names(df), value = TRUE)
    }
    if (length(pcol) == 0) {
        stop("Simulation parameter sheet must have a 'Parameter' column.")
    }
    if (length(vcol) == 0) {
        stop("Simulation parameter sheet must have a 'Value' column.")
    }
    params <- list()
    bool_params <- c("empirical", "non_linear_feature", "adherence_override")
    for (i in seq_len(nrow(df))) {
        nm <- trimws(as.character(df[[pcol]][i]))
        vl <- df[[vcol]][i]
        if (is.na(nm) || nm == "") {
            next
        }
        if (is.na(vl) || (is.character(vl) && trimws(vl) == "")) {
            next
        }
        if (is.character(vl) && tolower(vl) == "na") {
            next
        }
        if (nm %in% bool_params && is.character(vl)) {
            params[[nm]] <- tolower(vl) %in% c("true", "yes", "1")
        } else {
            nv <- suppressWarnings(as.numeric(vl))
            params[[nm]] <- if (!is.na(nv)) nv else vl
        }
    }
    params
}

validate_params <- function(p) {
    if (!is.list(p)) {
        stop("`p` must be a list.")
    }
    numeric_checks <- c(
        "num_patients",
        "num_visits",
        "rho_uv",
        "adherence_intercept",
        "adherence_severity",
        "outcome_intercept"
    )
    for (nm in numeric_checks) {
        if (!is.null(p[[nm]]) && !is.numeric(p[[nm]])) {
            stop(nm, " must be numeric.")
        }
        if (!is.null(p[[nm]]) && is.numeric(p[[nm]]) && !is.finite(p[[nm]])) {
            stop(nm, " must be finite.")
        }
    }
    # Check treatment effects are numeric
    trt_effect_names <- grep("^trt\\d+_outcome_effect$", names(p), value = TRUE)
    for (nm in trt_effect_names) {
        if (!is.null(p[[nm]]) && !is.numeric(p[[nm]])) {
            stop(nm, " must be numeric.")
        }
    }
    unknown <- setdiff(
        names(p),
        c(
            "num_patients",
            "num_visits",
            "n_cohorts",
            "rho_uv",
            "adherence_intercept",
            "adherence_severity",
            "adherence_age",
            "adherence_male",
            "adherence_time_trend",
            "adherence_lag_comp",
            "adherence_sd_subject",
            "adherence_type",
            "beta_concentration",
            "compliance_threshold",
            "outcome_intercept",
            "outcome_adherence",
            "outcome_time_trend",
            "outcome_sd_subject",
            "outcome_sd_error",
            "outcome_type",
            "treatment_prefix",
            "trt1_adherence_shift",
            "trt2_adherence_shift",
            "trt3_adherence_shift",
            "trt1_outcome_effect",
            "trt2_outcome_effect",
            "trt3_outcome_effect",
            "expected_compliance_min",
            "expected_compliance_max",
            "num_baseline_features",
            "empirical",
            "non_linear_feature"
        )
    )
    if (length(unknown) > 0) {
        warning(
            "unrecognized and will be ignored: ",
            paste(unknown, collapse = ", ")
        )
    }
    invisible(p)
}

get_true_effects <- function(p) {
    n_coh <- as.numeric(p$n_cohorts %||% 3)
    prefix <- p$treatment_prefix %||% "Treatment_"
    outcome_adherence <- as.numeric(p$outcome_adherence %||% 0)
    direct <- sapply(seq_len(n_coh), function(i) {
        as.numeric(p[[paste0("trt", i, "_outcome_effect")]] %||% 0)
    })
    mediated <- sapply(seq_len(n_coh), function(i) {
        shift <- as.numeric(p[[paste0("trt", i, "_adherence_shift")]] %||% 0)
        shift * outcome_adherence
    })
    total <- direct + mediated
    names(total) <- paste0(prefix, seq_len(n_coh))
    rel <- total - total[1]
    out <- rel
    attr(out, "absolute_effects") <- total
    attr(out, "reference") <- names(total)[1]
    attr(out, "truth_method") <- "reference-simulation"
    out
}

run_scenario_sweep <- function(
    base_params,
    param_name,
    param_values,
    level = c("pt", "obs"),
    seed = 12345,
    ...
) {
    level <- match.arg(level)
    results <- list()
    for (i in seq_along(param_values)) {
        p <- base_params
        p[[param_name]] <- param_values[i]
        dat <- run_simulation(p, seed = seed + i)
        weighted <- suppressWarnings(estimate_ps_and_weights(
            dat,
            level = level,
            seed = seed + i
        ))
        pops <- get_comparison_populations(weighted)
        res <- suppressWarnings(summarize_comparisons(
            weighted,
            pops,
            level = level
        ))
        res[[param_name]] <- param_values[i]
        results[[i]] <- res
    }
    do.call(rbind, results)
}

run_sensitivity_trimming <- function(
    weighted_data,
    populations,
    level = c("pt", "obs"),
    trim_levels = NULL,
    ...
) {
    level <- match.arg(level)
    if (is.null(trim_levels)) {
        trim_levels <- list(none = c(0, 1), moderate = c(0.05, 0.95))
    }
    vm <- default_var_map()
    results <- list()
    idx <- 0L
    for (nm in names(trim_levels)) {
        bounds <- trim_levels[[nm]]
        if (length(bounds) == 2 && bounds[1] > bounds[2]) {
            warning(
                "reversed trim bounds detected: ",
                paste(bounds, collapse = ", "),
                ". Swapping."
            )
            bounds <- sort(bounds, decreasing = TRUE)
        }
        if (
            !is.numeric(bounds) ||
                length(bounds) != 2 ||
                any(bounds < 0) ||
                any(bounds > 1)
        ) {
            stop("trim bounds must be a length-2 numeric vector in [0, 1].")
        }
        trimmed <- weighted_data
        if (nm != "none" && "ps_glm" %in% names(trimmed)) {
            mask <- trimmed$ps_glm >= bounds[1] & trimmed$ps_glm <= bounds[2]
            trimmed <- trimmed[mask, ]
        }
        pops_sub <- populations
        pops_sub$ITT <- pops_sub$ITT[
            pops_sub$ITT$PatientID %in% trimmed$PatientID,
        ]
        pops_sub$PP_obs <- pops_sub$PP_obs[
            pops_sub$PP_obs$PatientID %in% trimmed$PatientID,
        ]
        res <- suppressWarnings(summarize_comparisons(
            trimmed,
            pops_sub,
            level = level
        ))
        res$trim_level <- nm
        idx <- idx + 1L
        results[[idx]] <- res
    }
    do.call(rbind, results)
}

compute_performance_metrics <- function(
    replicated_results,
    true_effects,
    z_crit = 1.96,
    method_df = NULL,
    df = NULL
) {
    terms <- unique(replicated_results$Term)
    methods <- unique(replicated_results$Method)
    rows <- list()
    for (m in methods) {
        for (t in terms) {
            sub <- replicated_results[
                replicated_results$Method == m &
                    replicated_results$Term == t,
            ]
            if (nrow(sub) == 0) {
                next
            }
            true_val <- true_effects[t]
            if (is.null(true_val) || is.na(true_val)) {
                warning("true effect missing for ", t)
                next
            }
            est <- sub$Estimate
            bias <- mean(est) - true_val
            rmse <- sqrt(mean((est - true_val)^2))
            if (!is.null(sub$StdError) && !is.null(z_crit)) {
                se <- sub$StdError
                dof <- if (!is.null(method_df) && !is.na(method_df[m])) {
                    method_df[m]
                } else {
                    if (!is.null(df)) df else Inf
                }
                ci_low <- est - qt(1 - (1 - 0.95) / 2, df = dof) * se
                ci_high <- est + qt(1 - (1 - 0.95) / 2, df = dof) * se
                coverage <- mean(true_val >= ci_low & true_val <= ci_high)
            } else {
                coverage <- NA_real_
            }
            rows[[length(rows) + 1]] <- data.frame(
                Level = sub$Level[1],
                Method = m,
                Term = t,
                Bias = bias,
                RMSE = rmse,
                Coverage = coverage,
                N_Reps = nrow(sub),
                stringsAsFactors = FALSE
            )
        }
    }
    do.call(rbind, rows)
}

make_results_table <- function(df, format = c("gt", "kable", "df")) {
    format <- match.arg(format)
    if ("Usage" %in% names(df) && !"Coverage" %in% names(df)) {
        df$Coverage <- df$Usage
    }
    if (format == "df") {
        return(df)
    }
    if (format == "gt") {
        return(gt::gt(df))
    }
    if (format == "kable") return(knitr::kable(df))
}

run_effect_size_sweep <- function(
    base_params,
    effect_values = c(0, 0.5, 1.0),
    level = c("pt", "obs"),
    seed = 12345,
    ...
) {
    level <- match.arg(level)
    results <- list()
    for (i in seq_along(effect_values)) {
        p <- base_params
        n_coh <- as.numeric(p$n_cohorts %||% 3)
        for (j in seq_len(n_coh)) {
            p[[paste0("trt", j, "_outcome_effect")]] <- effect_values[i] *
                (j - 1)
        }
        dat <- run_simulation(p, seed = seed + i)
        weighted <- suppressWarnings(estimate_ps_and_weights(
            dat,
            level = level,
            seed = seed + i
        ))
        pops <- get_comparison_populations(weighted)
        res <- suppressWarnings(summarize_comparisons(
            weighted,
            pops,
            level = level
        ))
        res$effect_value <- effect_values[i]
        results[[i]] <- res
    }
    do.call(rbind, results)
}

run_replicated_scenario <- function(
    base_params,
    n_reps = 5,
    level = c("pt", "obs"),
    seed = 12345,
    ...
) {
    level <- match.arg(level)
    results <- list()
    for (i in seq_len(n_reps)) {
        dat <- run_simulation(base_params, seed = seed + i)
        weighted <- suppressWarnings(estimate_ps_and_weights(
            dat,
            level = level,
            seed = seed + i
        ))
        pops <- get_comparison_populations(weighted)
        res <- suppressWarnings(summarize_comparisons(
            weighted,
            pops,
            level = level
        ))
        res$rep <- i
        results[[i]] <- res
    }
    do.call(rbind, results)
}

run_full_simulation_matrix <- function(
    base_params,
    grid,
    n_reps = 1,
    level = c("pt", "obs"),
    parallel = FALSE,
    seed_base = 1,
    ...
) {
    level <- match.arg(level)
    results <- list()
    idx <- 0L
    for (i in seq_len(nrow(grid))) {
        p <- base_params
        for (nm in names(grid)) {
            if (nm %in% c("scenario_id", "Parameter", "Value")) {
                next
            }
            p[[nm]] <- grid[i, nm]
        }
        for (r in seq_len(n_reps)) {
            dat <- run_simulation(p, seed = seed_base + idx)
            weighted <- suppressWarnings(estimate_ps_and_weights(
                dat,
                level = level,
                seed = seed_base + idx
            ))
            pops <- get_comparison_populations(weighted)
            res <- suppressWarnings(summarize_comparisons(
                weighted,
                pops,
                level = level
            ))
            res$scenario_id <- grid[i, "scenario_id"] %||% i
            idx <- idx + 1L
            results[[idx]] <- res
        }
    }
    do.call(rbind, results)
}
