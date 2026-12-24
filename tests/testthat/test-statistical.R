library(testthat)
library(dplyr)
library(MLPScore)
library(generics)

options(MLPScore.test_mode = TRUE)

test_that("run_sensitivity_trimming executes successfully", {
    # Preparation with sufficient columns for summarize_comparisons
    dat <- data.frame(
        PatientID = paste0("P", 1:10),
        VisitNumber = 1,
        Treatment = factor(rep(c("Treatment_1", "Treatment_2"), 5)),
        Outcome = rnorm(10),
        w_glm = runif(10, 0.5, 2.0),
        Adherence = 0.5,
        Compliant = factor(rep(1, 10), levels = c(0, 1))
    )
    pops <- list(ITT = dat, PP_obs = dat)

    # Run trimming
    res <- suppressWarnings(run_sensitivity_trimming(
        dat,
        pops,
        level = "obs",
        trim_levels = list(mod = c(0.2, 0.8))
    ))

    expect_true("trim_level" %in% names(res))
    expect_true(any(res$trim_level == "mod"))
})

test_that("compute_performance_metrics summarizes replicated estimates and coverage", {
    replicated_results <- data.frame(
        Level = c("pt", "pt"),
        Method = c("PS_glm", "PS_glm"),
        Term = c("Treatment_2", "Treatment_2"),
        Estimate = c(1.0, 0.8),
        StdError = c(0.1, 0.1)
    )
    true_effects <- c(Treatment_2 = 1.0)

    perf <- compute_performance_metrics(
        replicated_results,
        true_effects,
        z_crit = 1.96
    )

    expect_equal(nrow(perf), 1)
    expect_equal(perf$N_Reps, 2)
    expect_equal(perf$Bias, -0.1, tolerance = 1e-8)
    expect_equal(perf$RMSE, sqrt(0.02), tolerance = 1e-8)
    expect_equal(perf$Coverage, 0.5, tolerance = 1e-8)
    expect_true("Coverage" %in% names(perf))
})

test_that("make_results_table works with Coverage and legacy Usage columns", {
    summary_df <- data.frame(
        Level = "pt",
        Method = "PS_glm",
        Term = "Treatment_2",
        Bias = -0.1,
        RMSE = 0.14159,
        Coverage = 0.5
    )

    tab_df <- make_results_table(summary_df, format = "gt")
    expect_s3_class(tab_df, "gt_tbl")

    tab_df_raw <- make_results_table(summary_df, format = "df")
    expect_s3_class(tab_df_raw, "data.frame")
    expect_equal(tab_df_raw$Coverage, 0.5)

    tab_kable <- make_results_table(summary_df, format = "kable")
    expect_true("knitr_kable" %in% class(tab_kable))

    legacy_df <- dplyr::rename(summary_df, Usage = Coverage)
    tab_legacy <- make_results_table(legacy_df, format = "df")
    expect_equal(tab_legacy$Coverage, 0.5)
})

test_that("new statistical and hardening features work correctly", {
    # 1. Sparse calibration bin reduction
    df_sparse <- data.frame(
        ps_glm = c(0.2, 0.2, 0.2, 0.8, 0.8, 0.8),
        Compliant = factor(c(0, 0, 1, 1, 1, 1), levels = c(0, 1))
    )
    expect_warning(
        cal_res <- get_calibration_data(
            df_sparse,
            ps_col = "ps_glm",
            n_bins = 5
        ),
        "Dynamically reduced n_bins"
    )
    expect_equal(nrow(cal_res), 1)

    # 2. S3 print method for populations
    pop_list <- list(
        ITT = data.frame(
            PatientID = 1:5,
            VisitNumber = 1,
            Treatment = "I",
            Adherence = 0.9
        ),
        PP_pt = data.frame(
            PatientID = 1:3,
            VisitNumber = 1,
            Treatment = "I",
            Adherence = 0.9
        ),
        PP_obs = data.frame(
            PatientID = 1:2,
            VisitNumber = 1,
            Treatment = "I",
            Adherence = 0.9
        )
    )
    attr(pop_list$PP_obs, "estimand_caveat") <- "Test Caveat"
    class(pop_list) <- c("mlpscore_population", class(pop_list))

    printed <- capture.output(print(pop_list))
    expect_true(any(grepl("Comparison Populations Object", printed)))
    expect_true(any(grepl("Test Caveat", printed)))

    # 3. GEE corstr selection and fallback_to_model_se
    vm <- list(
        id = "PatientID",
        visit = "VisitNumber",
        treatment = "Treatment",
        outcome = "Outcome",
        adherence = "Adherence",
        compliant = "Compliant",
        matching_features = character(0),
        repeated_features = character(0)
    )
    dat_no_id <- data.frame(
        PatientID = c(1, 2, 3),
        VisitNumber = c(1, 1, 1),
        Treatment = factor(c("C", "I", "I")),
        Outcome = c(1, 2, 3),
        w_glm = c(1, 1, 1),
        Adherence = c(0.9, 0.9, 0.9),
        ps_glm = c(0.5, 0.5, 0.5)
    )
    pops_mock <- list(
        ITT = dat_no_id,
        PP_obs = dat_no_id
    )
    dat_no_id_bad <- dat_no_id
    dat_no_id_bad$PatientID <- NA
    pops_mock_bad <- list(
        ITT = dat_no_id_bad,
        PP_obs = dat_no_id_bad
    )

    expect_warning(
        sum_res <- summarize_comparisons(
            dat_no_id_bad,
            pops_mock_bad,
            level = "obs",
            fallback_to_model_se = FALSE,
            var_map = vm
        ),
        "Standard errors are NA"
    )
    expect_true(all(is.na(sum_res$StdError)))

    expect_warning(
        sum_res_fallback <- summarize_comparisons(
            dat_no_id_bad,
            pops_mock_bad,
            level = "obs",
            fallback_to_model_se = TRUE,
            var_map = vm
        ),
        "Standard errors fell back to model-based"
    )
    expect_true(all(!is.na(sum_res_fallback$StdError)))

    # 4. AIPW integration within summarize_comparisons
    dat_aipw <- dat_no_id
    dat_aipw$Treatment <- factor(c("C", "I", "I"))
    dat_aipw$ps_glm <- c(0.4, 0.6, 0.6)
    dat_aipw$w_glm <- c(2.5, 1.6666, 1.6666)
    pops_aipw <- list(
        ITT = dat_aipw,
        PP_obs = dat_aipw
    )

    sum_aipw <- suppressWarnings(summarize_comparisons(
        dat_aipw,
        pops_aipw,
        level = "obs",
        estimate_aipw = TRUE,
        fallback_to_model_se = TRUE,
        var_map = vm
    ))
    expect_true(any(grepl("AIPW_", sum_aipw$Method)))

    # 5. Multiplicity adjustment in run_per_protocol_analysis across cutoffs
    sim_dat <- data.frame(
        PatientID = rep(1:20, each = 3),
        VisitNumber = rep(1:3, 20),
        Treatment = factor(rep(c("C", "I"), each = 30)),
        Outcome = rnorm(60),
        Adherence = runif(60, 0.5, 1.0)
    )
    res_multi <- suppressWarnings(run_per_protocol_analysis(
        sim_dat,
        cutoffs = c(0.7, 0.8),
        level = "pt",
        adjust_multiplicity = TRUE,
        var_map = vm
    ))
    expect_true("p.adjusted" %in% names(res_multi$cutoff_0.7$results))
})

test_that("mlpscore_result S3 subsetting preserves attributes and classes", {
    df <- data.frame(
        id = 1:5,
        Treatment = factor(c("C", "C", "I", "I", "I")),
        ps_glm = c(0.4, 0.4, 0.6, 0.6, 0.6)
    )
    df <- new_mlpscore_result(
        df,
        outcome_type = "continuous",
        weighting_level = "obs",
        ps_target = "compliance",
        estimand_label = "per-visit adherent contrast (legacy PP_obs)",
        var_map = default_var_map(),
        control = ps_control()
    )

    # Subset rows
    sub_rows <- df[1:3, ]
    expect_s3_class(sub_rows, "mlpscore_result")
    expect_identical(attr(sub_rows, "weighting_level"), "obs")
    expect_identical(attr(sub_rows, "outcome_type"), "continuous")

    # Subset columns
    sub_cols <- df[, c("id", "Treatment")]
    expect_s3_class(sub_cols, "mlpscore_result")
    expect_identical(attr(sub_cols, "weighting_level"), "obs")
})

test_that("summarize_comparisons strictly validates weighting_level", {
    vm <- list(
        id = "PatientID",
        visit = "VisitNumber",
        treatment = "Treatment",
        outcome = "Outcome",
        adherence = "Adherence",
        compliant = "Compliant",
        matching_features = character(0),
        repeated_features = character(0)
    )
    dat <- data.frame(
        PatientID = c(1, 2, 3),
        VisitNumber = c(1, 1, 1),
        Treatment = factor(c("C", "I", "I")),
        Outcome = c(1, 2, 3),
        w_glm = c(1, 1, 1),
        Adherence = c(0.9, 0.9, 0.9),
        ps_glm = c(0.5, 0.5, 0.5)
    )
    pops <- list(ITT = dat, PP_obs = dat)

    # Warning: attribute missing
    attr(dat, "weighting_level") <- NULL
    expect_warning(
        summarize_comparisons(dat, pops, level = "obs", var_map = vm),
        "Required metadata attribute 'weighting_level' is missing"
    )

    # Error: attribute mismatches level parameter
    attr(dat, "weighting_level") <- "pt"
    expect_error(
        summarize_comparisons(dat, pops, level = "obs", var_map = vm),
        "does not match weighting_level in weighted_data"
    )
})

test_that("run_per_protocol_analysis adjust_methods works correctly", {
    vm <- list(
        id = "PatientID",
        visit = "VisitNumber",
        treatment = "Treatment",
        outcome = "Outcome",
        adherence = "Adherence",
        compliant = "Compliant",
        matching_features = character(0),
        repeated_features = character(0)
    )
    sim_dat <- data.frame(
        PatientID = rep(1:20, each = 3),
        VisitNumber = rep(1:3, 20),
        Treatment = factor(rep(c("C", "I"), each = 30)),
        Outcome = rnorm(60),
        Adherence = runif(60, 0.5, 1.0)
    )

    # Specify only "ITT" to be adjusted
    res_subset <- suppressWarnings(run_per_protocol_analysis(
        sim_dat,
        cutoffs = c(0.7, 0.8),
        level = "pt",
        adjust_multiplicity = TRUE,
        adjust_methods = "ITT",
        var_map = vm
    ))

    results_df <- res_subset$cutoff_0.7$results
    expect_true("p.adjusted" %in% names(results_df))
    # ITT should have a non-NA adjusted p-value
    itt_adj <- results_df$p.adjusted[results_df$Method == "ITT"]
    expect_true(all(!is.na(itt_adj)))
    # Other methods (like Naive_unweighted) should have NA adjusted p-value
    other_adj <- results_df$p.adjusted[results_df$Method != "ITT"]
    expect_true(all(is.na(other_adj)))
})

test_that("check_positivity and trim_weights validations and renormalization work", {
    # 1. check_positivity bounds validation
    dat <- data.frame(
        ps_glm = c(0.1, 0.5, 0.9),
        Treatment = factor(c("A", "A", "B"))
    )
    expect_error(
        check_positivity(dat, "ps_glm", trim_quantiles = c(0.9, 0.1)),
        "trim_quantiles must be a length-2 numeric vector"
    )
    expect_error(
        check_positivity(
            dat,
            "ps_glm",
            low_threshold = 0.8,
            high_threshold = 0.2
        ),
        "low_threshold and high_threshold must satisfy"
    )

    # 2. trim_weights renormalization
    weighted_dat <- data.frame(
        PatientID = 1:10,
        w_glm = c(0.5, 0.5, 0.5, 0.5, 0.5, 2.0, 2.0, 2.0, 2.0, 2.0) # Mean is 1.25
    )
    res_trimmed <- trim_weights(
        weighted_dat,
        quantiles = c(0.1, 0.9),
        renormalize = TRUE
    )
    # The mean of res_trimmed$w_glm should be exactly 1
    expect_equal(mean(res_trimmed$w_glm), 1)
})

test_that("validate_params unrecognized parameter warning works", {
    p <- list(
        num_patients = 10,
        num_visits = 2,
        rho_uv = 0.5,
        adherence_intercept = 0,
        unrecognized_covariate = 4.2
    )
    expect_warning(validate_params(p), "unrecognized and will be ignored")
})

test_that("validate_weights and diagnose_weights work correctly", {
    # 1. validate_weights validation cases
    expect_error(validate_weights("not numeric"), "must be numeric")
    expect_error(validate_weights(c(-1, 0.5)), "negative")
    expect_error(validate_weights(c(Inf, 0.5)), "infinite")
    expect_error(validate_weights(c(NA, 0.5), allow_na = FALSE), "NA values")
    expect_error(validate_weights(c(0, 0, 0)), "all zero")

    # Valid call should pass cleanly
    expect_equal(validate_weights(c(0.5, 1.5)), c(0.5, 1.5))

    # 2. diagnose_weights computes correct stats
    weights <- c(1.0, 2.0, 3.0, 4.0)
    diag <- diagnose_weights(weights, label = "test_glm")
    expect_s3_class(diag, "tbl_df")
    expect_equal(diag$method, "test_glm")
    expect_equal(diag$n, 4)
    expect_equal(diag$mean, 2.5)
    expect_equal(diag$min, 1.0)
    expect_equal(diag$max, 4.0)
})

test_that("new API hardening and validation updates work correctly", {
    # 1. get_comparison_populations warns about cross-sectional PP_obs vs cumulative IPCW
    vm <- list(
        id = "PatientID",
        visit = "VisitNumber",
        treatment = "Treatment",
        outcome = "Outcome",
        adherence = "Adherence",
        compliant = "Compliant",
        matching_features = character(0),
        repeated_features = character(0)
    )
    dat <- data.frame(
        PatientID = c(1, 2, 3),
        VisitNumber = c(1, 1, 1),
        Treatment = factor(c("C", "I", "I")),
        Outcome = c(1, 2, 3),
        w_glm = c(1, 1, 1),
        Adherence = c(0.9, 0.9, 0.9),
        ps_glm = c(0.5, 0.5, 0.5)
    )
    attr(dat, "weighting_level") <- "obs"
    attr(dat, "outcome_type") <- "continuous"
    rlang::reset_message_verbosity("mlpscore_ppobs_inform")
    expect_message(
        get_comparison_populations(dat, var_map = vm),
        "PP_obs is the package's per-visit adherent subset"
    )

    # 2. fit_aipw input validation
    expect_error(
        fit_aipw("not a df", "ps_glm", var_map = vm),
        "'data' must be data.frame"
    )
    expect_error(fit_aipw(dat, 123, var_map = vm), "'ps_col' must be character")
    expect_error(
        fit_aipw(dat, "ps_glm", ps_clip_bounds = "not numeric", var_map = vm),
        "'ps_clip_bounds' must be numeric"
    )

    # 3. compute_stabilized_weights validation
    expect_error(
        compute_stabilized_weights("not numeric", 0.5, 1, c(0.01, 0.99)),
        "'ps' must be numeric"
    )

    # 4. get_model_se warns and returns NA instead of hard-stopping when SE column is missing
    mock_model <- list()
    class(mock_model) <- "mock_class"
    mock_summary <- list(
        coefficients = matrix(
            c(1.5, 2.5),
            ncol = 1,
            dimnames = list(c("(Intercept)", "TreatmentI"), "Estimate")
        )
    )
    summary.mock_class <- function(object, ...) mock_summary
    registerS3method("summary", "mock_class", summary.mock_class)

    expect_warning(
        MLPScore:::get_model_se(mock_model),
        "Could not find standard error column in coefficients table"
    )
})

test_that("AIPW statistical corrections: factor binary outcome and default formula visit/repeated features", {
    vm <- list(
        id = "PatientID",
        visit = "VisitNumber",
        treatment = "Treatment",
        outcome = "Outcome",
        adherence = "Adherence",
        compliant = "Compliant",
        matching_features = "Age",
        repeated_features = "ConcurrentMedication"
    )
    dat <- data.frame(
        PatientID = c(1, 1, 2, 2, 3, 3),
        VisitNumber = c(1, 2, 1, 2, 1, 2),
        Treatment = factor(c("C", "C", "I", "I", "I", "I")),
        Outcome = factor(
            c("No", "Yes", "No", "No", "Yes", "Yes"),
            levels = c("No", "Yes")
        ),
        Age = c(50, 50, 60, 60, 45, 45),
        ConcurrentMedication = c(1, 0, 1, 1, 0, 1),
        ps_glm = c(0.4, 0.4, 0.6, 0.6, 0.6, 0.6)
    )

    res <- suppressWarnings(fit_aipw(dat, ps_col = "ps_glm", var_map = vm))

    form_str <- format(formula(res$outcome_model))
    expect_true(grepl("Age", form_str))
    expect_true(grepl("VisitNumber", form_str))
    expect_true(grepl("ConcurrentMedication", form_str))

    expect_true(is.finite(res$estimate))
    expect_true(is.finite(res$se))
})

test_that("known_allocation in propensity score weighting", {
    vm <- default_var_map()
    dat <- data.frame(
        PatientID = 1:20,
        VisitNumber = 1,
        Treatment = factor(rep(c("C", "I"), each = 10)),
        Outcome = rnorm(20),
        Adherence = runif(20, 0.5, 1.0),
        Compliant = factor(rep(1, 20), levels = c(0, 1)),
        Age = rnorm(20)
    )

    # 1. Test ps_control validation of known_allocation
    expect_error(ps_control(known_allocation = -0.5))
    expect_error(ps_control(known_allocation = 1.5))

    # 2. Test estimate_ps_and_weights with known_allocation (scalar)
    ctrl <- ps_control(known_allocation = 0.5, test_mode = TRUE)
    res <- suppressWarnings(estimate_ps_and_weights(
        dat,
        level = "pt",
        ps_target = "treatment",
        control = ctrl
    ))
    expect_equal(unique(res$p_marg), 0.5)

    # 3. Test estimate_ps_and_weights with known_allocation (vector)
    ctrl_vec <- ps_control(known_allocation = rep(0.4, 20), test_mode = TRUE)
    res_vec <- suppressWarnings(estimate_ps_and_weights(
        dat,
        level = "pt",
        ps_target = "treatment",
        control = ctrl_vec
    ))
    expect_equal(unique(res_vec$p_marg), 0.4)
})

test_that("get_calibration_data calculates slopes and intercepts", {
    vm <- default_var_map()
    dat <- data.frame(
        PatientID = 1:50,
        VisitNumber = 1,
        Treatment = factor(rep(c("C", "I"), each = 25)),
        Outcome = rnorm(50),
        Compliant = factor(rep(c(0, 1), each = 25)),
        Age = rnorm(50)
    )
    # Mock propensity score
    dat$ps_glm <- rep(c(0.2, 0.8), each = 25)
    attr(dat, "ps_target") <- "compliance"

    cal_data <- get_calibration_data(
        dat,
        ps_col = "ps_glm",
        var_map = vm,
        n_bins = 2
    )

    expect_true("calibration_slope" %in% names(attributes(cal_data)))
    expect_true("calibration_intercept" %in% names(attributes(cal_data)))
    expect_true(is.finite(attr(cal_data, "calibration_slope")))
    expect_true(is.finite(attr(cal_data, "calibration_intercept")))
})

test_that("calculate_ps_diagnostics supports SMD grouping on PP subsets", {
    vm <- default_var_map()
    dat <- data.frame(
        PatientID = 1:10,
        VisitNumber = 1,
        Treatment = factor(rep(c("C", "I"), each = 5)),
        Outcome = rnorm(10),
        Compliant = factor(rep(1, 10)), # Degenerate compliance
        Age = rnorm(10)
    )
    dat$w_glm <- rep(1, 10)
    dat$ps_glm <- rep(0.5, 10)

    # Run diagnostics with degenerate Compliant, grouping should auto-switch to Treatment
    diag <- calculate_ps_diagnostics(dat, var_map = vm)
    expect_true(any(!is.na(diag$SMD$Unweighted)))
})

test_that("S3 broom methods function correctly", {
    vm <- default_var_map()
    summary_df <- data.frame(
        Method = c("PS_glm", "PS_glm"),
        Term = c("TreatmentI", "Age"),
        Estimate = c(0.5, 0.2),
        StdError = c(0.1, 0.05),
        Level = c("pt", "pt"),
        Population = c("PP_pt", "PP_pt"),
        Estimand = c("ATE", "ATE"),
        VarianceMethod = c("analytic", "analytic"),
        stringsAsFactors = FALSE
    )
    class(summary_df) <- c("mlpscore_summary", class(summary_df))

    # 1. Test tidy with confidence intervals
    tidied <- tidy(summary_df, conf.int = TRUE)
    expect_true("conf.low" %in% names(tidied))
    expect_true("conf.high" %in% names(tidied))

    # 2. Test glance returns scalar summaries
    glanced <- glance(summary_df)
    expect_equal(nrow(glanced), 1)
    expect_true(is.numeric(glanced$n_methods))
    expect_true(is.numeric(glanced$n_terms))
})

test_that("weighted_variance computes correct values", {
    x <- c(1, 2, 3)
    w <- c(1, 1, 1)
    expect_equal(weighted_variance(x, w), 1, tolerance = 1e-10)

    # Check scale invariance
    expect_equal(weighted_variance(x, w * 5), 1, tolerance = 1e-10)
})

test_that("calculate_ps_diagnostics supports smd_denominator", {
    set.seed(42)
    dat <- data.frame(
        PatientID = 1:10,
        VisitNumber = 1,
        Treatment = factor(rep(c("C", "I"), each = 5)),
        Outcome = rnorm(10),
        Compliant = factor(rep(1, 10)),
        Age = c(rnorm(5, 0, 1), rnorm(5, 1, 2))
    )
    dat$w_glm <- runif(10, 0.5, 2.0)
    dat$ps_glm <- rep(0.5, 10)
    vm <- default_var_map(matching_features = "Age")

    d_pooled <- calculate_ps_diagnostics(
        dat,
        var_map = vm,
        smd_denominator = "pooled"
    )
    d_treated <- calculate_ps_diagnostics(
        dat,
        var_map = vm,
        smd_denominator = "treated"
    )
    d_control <- calculate_ps_diagnostics(
        dat,
        var_map = vm,
        smd_denominator = "control"
    )

    expect_true(is.finite(d_pooled$SMD$w_glm[1]))
    expect_true(is.finite(d_treated$SMD$w_glm[1]))
    expect_true(is.finite(d_control$SMD$w_glm[1]))
})

test_that("plot_love and plot_overlap return ggplot objects", {
    set.seed(42)
    dat <- data.frame(
        PatientID = 1:10,
        VisitNumber = 1,
        Treatment = factor(rep(c("C", "I"), each = 5)),
        Outcome = rnorm(10),
        Compliant = factor(rep(c(0, 1), each = 5)),
        Age = rnorm(10)
    )
    dat$w_glm <- runif(10, 0.5, 2.0)
    dat$ps_glm <- runif(10, 0.2, 0.8)
    vm <- default_var_map(matching_features = "Age")

    diags <- calculate_ps_diagnostics(dat, var_map = vm)

    p_love <- plot_love(diags)
    p_overlap <- plot_overlap(diags)

    expect_s3_class(p_love, "ggplot")
    expect_s3_class(p_overlap, "ggplot")
})

test_that("check_positivity returns mlpscore_positivity_check class and prints", {
    dat <- data.frame(
        ps = runif(10),
        Treatment = factor(rep(c("C", "I"), each = 5))
    )
    res <- check_positivity(dat, "ps")
    expect_s3_class(res, "mlpscore_positivity_check")

    printed <- capture.output(print(res))
    expect_true(any(grepl("Positivity Check Results", printed)))
})

test_that("fit_aipw reuses .co_fold splits from data", {
    set.seed(42)
    dat <- data.frame(
        PatientID = rep(1:5, each = 2),
        VisitNumber = rep(1:2, 5),
        Treatment = factor(rep(c("C", "I"), each = 5)),
        Outcome = rnorm(10),
        Compliant = factor(rep(c(0, 1), each = 5)),
        Age = rnorm(10)
    )
    dat$ps_glm <- runif(10, 0.2, 0.8)
    dat$.co_fold <- rep(1:2, 5)
    vm <- default_var_map(matching_features = "Age")

    res <- fit_aipw(dat, "ps_glm", var_map = vm, cross_fit = TRUE)
    expect_true(res$cross_fit)
    expect_equal(res$folds, 2L)
})

test_that("Random Forest detects non-linear XOR interactions better than GLM", {
    # Random forests differ between platforms even with the same seed. Use enough
    # trees and patients that the result does not depend on the draw.
    set.seed(42)
    n_pat <- 800
    x1 <- rnorm(n_pat)
    x2 <- rnorm(n_pat)
    p_true <- 1 / (1 + exp(-3.0 * (x1 * x2)))
    comp <- rbinom(n_pat, 1, p_true)
    df_xor <- data.frame(
        ID = paste0("P", 1:n_pat),
        Visit = 1,
        Trt = "A",
        X1 = x1,
        X2 = x2,
        Compliant = factor(comp, levels = c(0, 1)),
        Adherence = comp,
        Outcome = rnorm(n_pat),
        stringsAsFactors = FALSE
    )
    v_map <- default_var_map(
        id = "ID",
        visit = "Visit",
        treatment = "Trt",
        outcome = "Outcome",
        adherence = "Adherence",
        matching_features = c("X1", "X2")
    )

    weighted_xor <- suppressWarnings(estimate_ps_and_weights(
        df_xor,
        level = "pt",
        var_map = v_map,
        control = ps_control(
            n_folds = 2,
            test_mode = TRUE,
            trees = list(rf = 200)
        ),
        seed = 42
    ))

    cal_glm <- get_calibration_data(weighted_xor, "ps_glm", var_map = v_map)
    cal_rf <- get_calibration_data(weighted_xor, "ps_rf", var_map = v_map)

    auc_glm <- attr(cal_glm, "roc_auc")
    auc_rf <- attr(cal_rf, "roc_auc")

    expect_true(auc_rf > 0.65)
    expect_true(auc_glm < 0.60)
    expect_true(auc_rf > auc_glm + 0.10)
})
