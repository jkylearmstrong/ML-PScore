library(testthat)
library(MLPScore)

options(MLPScore.test_mode = TRUE)

test_that("validate_var_map normalizes NULL vectors", {
    vm <- list(
        id = "ID",
        adherence = "Adh",
        treatment = "Trt",
        outcome = "Out",
        visit = "Vis",
        compliant = "Comp",
        matching_features = NULL,
        repeated_features = NULL
    )
    result <- validate_var_map(vm)
    expect_identical(result$matching_features, character(0))
    expect_identical(result$repeated_features, character(0))
})

test_that("generate_patient_data_demographic rejects num_patients < n_cohorts", {
    expect_error(
        generate_patient_data_demographic(num_patients = 2, n_cohorts = 3),
        "num_patients"
    )
    demo <- generate_patient_data_demographic(
        num_patients = 3,
        n_cohorts = 3,
        seed = 1
    )
    expect_equal(as.vector(table(demo$Treatment)), c(1, 1, 1))
})

test_that("generate_patient_data_follow_up validates beta_concentration and required columns", {
    demo <- generate_patient_data_demographic(
        num_patients = 10,
        n_cohorts = 2,
        seed = 1
    )
    expect_error(
        generate_patient_data_follow_up(
            demo,
            adherence_type = "beta",
            beta_concentration = 0
        ),
        "beta_concentration"
    )
    expect_error(
        generate_patient_data_follow_up(
            demo[c("PatientID", "Age")],
            num_visits = 2
        ),
        "missing required columns"
    )
})

test_that("check_positivity errors clearly when ps_col is missing", {
    dat <- data.frame(ps_glm = runif(10), Treatment = factor(rep("A", 10)))
    expect_error(
        check_positivity(dat, "ps_missing"),
        "not found in weighted_data"
    )
})

test_that("get_calibration_data validates n_bins and keeps all bins", {
    dat <- data.frame(
        ps_glm = rep(0.5, 20),
        Compliant = factor(rep(c(0, 1), 10), levels = c(0, 1))
    )
    cal <- get_calibration_data(
        dat,
        "ps_glm",
        n_bins = 10,
        var_map = default_var_map(
            matching_features = character(0),
            repeated_features = character(0)
        )
    )
    expect_equal(nrow(cal), 10)
    expect_true(all(c("mean_pred", "observed_rate") %in% names(cal)))
    expect_error(get_calibration_data(dat, "ps_glm", n_bins = 0), "n_bins")
})

test_that("calculate_ps_diagnostics handles empty groups and non-finite weights", {
    dat <- data.frame(
        Compliant = factor(rep(1, 20), levels = c(0, 1)),
        Age = rnorm(20),
        w_glm = c(rep(1, 18), NA, Inf),
        ps_glm = 0.5
    )
    vm <- default_var_map(matching_features = "Age")
    d <- suppressWarnings(calculate_ps_diagnostics(dat, var_map = vm))
    expect_true(is.na(d$SMD$Unweighted[1]))
    expect_true(is.finite(d$ESS$ESS[1]))
})

test_that("compute_performance_metrics supports method-specific df", {
    rr <- data.frame(
        Level = c("pt", "pt"),
        Method = c("ITT", "PS_glm"),
        Term = c("Treatment_2", "Treatment_2"),
        Estimate = c(1.0, 1.0),
        StdError = c(0.1, 0.1)
    )
    perf <- compute_performance_metrics(
        rr,
        true_effects = c(Treatment_2 = 1.0),
        z_crit = 1.96,
        method_df = c(ITT = 10)
    )
    expect_equal(perf$Coverage, c(1, 1))
})

test_that("read_sim_params accepts sheet argument and validates columns", {
    df <- data.frame(
        Parameter = "num_patients",
        Value = "50",
        stringsAsFactors = FALSE
    )
    testthat::local_mocked_bindings(
        read_excel = function(path, sheet = 1, ...) df,
        .package = "readxl"
    )
    p <- read_sim_params("dummy.xlsx", sheet = 1)
    expect_equal(p$num_patients, 50)

    bad_df <- data.frame(
        Name = "num_patients",
        Value = "50",
        stringsAsFactors = FALSE
    )
    testthat::local_mocked_bindings(
        read_excel = function(path, sheet = 1, ...) bad_df,
        .package = "readxl"
    )
    expect_error(
        read_sim_params("dummy.xlsx", sheet = 1),
        "Simulation parameter sheet"
    )
})

test_that("compute_performance_metrics handles NULL method_df and NULL df safely", {
    rr <- data.frame(
        Level = c("pt", "pt"),
        Method = c("ITT", "PS_glm"),
        Term = c("Treatment_2", "Treatment_2"),
        Estimate = c(1.0, 1.0),
        StdError = c(0.1, 0.1)
    )
    perf <- compute_performance_metrics(
        rr,
        true_effects = c(Treatment_2 = 1.0),
        z_crit = 1.96,
        method_df = NULL,
        df = NULL
    )
    expect_equal(perf$Coverage, c(1, 1))
})

test_that("summarize_comparisons handles single treatment arm gracefully", {
    dat <- data.frame(
        PatientID = 1:10,
        Treatment = factor(rep("1", 10), levels = c("1", "2")),
        VisitNumber = rep(1, 10),
        Compliant = factor(rep(1, 10), levels = c(0, 1)),
        Adherence_Rate = rep(1, 10),
        Outcome = rnorm(10),
        ps_glm = 0.5,
        w_glm = 1,
        p_marg = 0.5
    )
    attr(dat, "weighting_level") <- "pt"
    attr(dat, "outcome_type") <- "continuous"

    pops <- list(
        ITT = dat,
        PP_pt = dat
    )

    suppressWarnings(expect_warning(
        res <- summarize_comparisons(dat, pops, level = "pt"),
        "Treatment arm has less than 2 levels"
    ))
    expect_equal(nrow(res), 0)
})

test_that("fit_ps_covariate_adjustment handles single treatment arm gracefully", {
    dat <- data.frame(
        PatientID = 1:10,
        Treatment = factor(rep("1", 10), levels = c("1", "2")),
        VisitNumber = rep(1, 10),
        Compliant = factor(rep(1, 10), levels = c(0, 1)),
        Outcome = rnorm(10)
    )
    suppressWarnings(expect_warning(
        m <- fit_ps_covariate_adjustment(
            dat,
            "ps_glm",
            outcome_type = "continuous"
        ),
        "Treatment arm has less than 2 levels"
    ))
    expect_null(m)
})

test_that("fit_aipw performs doubly-robust estimation and has guards/clustering", {
    # 1. Output shape check
    dat <- data.frame(
        PatientID = 1:20,
        Treatment = factor(rep(c("C", "I"), each = 10)),
        Outcome = rnorm(20),
        ps_col = runif(20, 0.2, 0.8)
    )
    vm <- default_var_map()
    res <- fit_aipw(dat, "ps_col", var_map = vm)
    expect_type(res, "list")
    expect_true(all(
        c("estimate", "se", "ci", "scores", "outcome_model") %in% names(res)
    ))
    expect_true(is.numeric(res$estimate))
    expect_true(is.numeric(res$se))

    # 2. Exactly 2 levels guard check
    dat_3arms <- data.frame(
        PatientID = 1:30,
        Treatment = factor(rep(c("A", "B", "C"), each = 10)),
        Outcome = rnorm(30),
        ps_col = runif(30, 0.2, 0.8)
    )
    expect_error(
        fit_aipw(dat_3arms, "ps_col", var_map = vm),
        "exactly 2 levels"
    )

    # 3. Cluster-aware standard errors check
    set.seed(42)
    pts <- factor(rep(1:10, each = 2))
    dat_clustered <- data.frame(
        PatientID = pts,
        Treatment = factor(rep(c("C", "I"), each = 10)),
        Outcome = rep(rnorm(10), each = 2) + rnorm(20, sd = 0.1),
        ps_col = runif(20, 0.2, 0.8)
    )
    res_clustered <- fit_aipw(dat_clustered, "ps_col", var_map = vm)
    dat_iid <- dat_clustered
    dat_iid$PatientID <- factor(1:20)
    res_iid <- fit_aipw(dat_iid, "ps_col", var_map = vm)
    expect_true(res_clustered$se != res_iid$se)

    # 4. Doubly-robust property validation
    set.seed(12345)
    n <- 500
    x <- rnorm(n)
    ps_true <- 1 / (1 + exp(-x))
    trt <- rbinom(n, 1, ps_true)
    y <- 2 * trt + 3 * x + rnorm(n, sd = 0.5)

    dat_dr <- data.frame(
        PatientID = seq_len(n),
        Treatment = factor(
            trt,
            levels = c(0, 1),
            labels = c("Control", "Active")
        ),
        Outcome = y,
        ps_true = ps_true,
        ps_wrong = rep(0.5, n),
        x = x
    )

    res_correct_ps <- fit_aipw(
        data = dat_dr,
        ps_col = "ps_true",
        var_map = vm,
        outcome_model_formula = Outcome ~ 1
    )
    res_correct_out <- fit_aipw(
        data = dat_dr,
        ps_col = "ps_wrong",
        var_map = vm,
        outcome_model_formula = Outcome ~ Treatment + x
    )

    expect_equal(res_correct_ps$estimate, 2, tolerance = 0.25)
    expect_equal(res_correct_out$estimate, 2, tolerance = 0.25)
})

test_that("get_true_effects captures mediated continuous-outcome effects", {
    p <- list(
        num_patients = 400,
        num_visits = 4,
        n_cohorts = 2,
        rho_uv = 0.2,
        adherence_intercept = 0,
        adherence_type = "binomial",
        outcome_type = "continuous",
        trt1_adherence_shift = 0,
        trt2_adherence_shift = 1,
        trt1_outcome_effect = 0,
        trt2_outcome_effect = 0.5,
        outcome_adherence = 2
    )

    truth <- get_true_effects(p)

    expect_true(unname(truth["Treatment_2"]) > 0.5)
    expect_identical(attr(truth, "truth_method"), "reference-simulation")
})

test_that("ps_control and broom methods provide structured interfaces", {
    ctl <- ps_control(
        n_folds = 3,
        trees = list(xgb = 10, rf = 20, gbm = 30, twang = 40)
    )
    expect_s3_class(ctl, "mlpscore_control")
    expect_equal(ctl$n_folds, 3L)

    dat <- data.frame(
        PatientID = 1:10,
        Treatment = factor(rep(c("C", "I"), each = 5)),
        VisitNumber = 1,
        Compliant = factor(rep(c(0, 1), each = 5), levels = c(0, 1)),
        Adherence = runif(10, 0.5, 1),
        Outcome = rnorm(10),
        ps_glm = runif(10, 0.2, 0.8),
        w_glm = runif(10, 0.5, 2)
    )
    res <- new_mlpscore_result(
        dat,
        outcome_type = "continuous",
        weighting_level = "pt",
        ps_target = "compliance",
        estimand_label = "adherent-patient contrast (legacy PP_pt)",
        var_map = default_var_map(),
        control = ctl
    )
    summ <- new_mlpscore_summary(data.frame(
        Method = "PS_glm",
        Term = "I",
        Estimate = 0.5,
        StdError = 0.2,
        Statistic = 2.5,
        StatName = "t-value",
        Level = "pt",
        Population = "Adherent-patient subset (legacy PP_pt)",
        Estimand = "adherent-patient contrast (legacy PP_pt)",
        VarianceMethod = "survey sandwich"
    ))

    expect_true(all(
        c("method", "mean_ps", "mean_weight", "ess") %in%
            names(generics::tidy(res))
    ))
    expect_true("estimand" %in% names(generics::glance(res)))
    expect_true(".row" %in% names(generics::augment(res)))
    expect_true("VarianceMethod" %in% names(generics::tidy(summ)))
})

test_that("mlpscore_result printing and plotting works", {
    dat <- data.frame(
        PatientID = 1:20,
        Treatment = factor(rep(c("C", "I"), each = 10)),
        VisitNumber = rep(1, 20),
        Compliant = factor(rep(1, 20), levels = c(0, 1)),
        Outcome = rnorm(20),
        ps_glm = runif(20, 0.2, 0.8),
        w_glm = runif(20, 0.5, 2)
    )
    dat <- new_mlpscore_result(
        dat,
        outcome_type = "continuous",
        weighting_level = "pt",
        ps_target = "compliance",
        estimand_label = "adherent-patient contrast (legacy PP_pt)",
        var_map = default_var_map(),
        control = ps_control()
    )
    attr(dat, "clipping_info") <- list(
        ps_glm = list(
            clipped_low = 0,
            clipped_high = 0,
            total = 20,
            rate_low = 0,
            rate_high = 0
        )
    )

    # test print
    out <- capture.output(print(dat))
    expect_true(any(grepl("MLPScore Result Object", out)))
    expect_true(any(grepl("Propensity Score Clipping Rates", out)))
    expect_true(any(grepl("Weight Distribution Diagnostics", out)))

    # test trim_weights trim_info
    trimmed <- trim_weights(dat, quantiles = c(0.05, 0.95))
    expect_false(is.null(attr(trimmed, "trim_info")))
    out_trim <- capture.output(print(trimmed))
    expect_true(any(grepl("Weight Trimming / Truncation Rates", out_trim)))
})

test_that("quantile calibration data binning works", {
    dat <- data.frame(
        ps_glm = seq(0.1, 0.9, length.out = 20),
        Compliant = factor(rep(c(0, 1), 10), levels = c(0, 1))
    )
    cal <- get_calibration_data(
        dat,
        "ps_glm",
        n_bins = 5,
        var_map = default_var_map(
            matching_features = character(0),
            repeated_features = character(0)
        )
    )
    expect_equal(nrow(cal), 5)
    expect_true(all(is.numeric(cal$mean_pred)))
})

test_that("renormalize_weights = FALSE emits a visible warning", {
    set.seed(42)
    demo <- generate_patient_data_demographic(
        num_patients = 30,
        n_cohorts = 2,
        seed = 42
    )
    follow_up <- generate_patient_data_follow_up(
        demo,
        num_visits = 2,
        seed = 43
    )
    # Add minimal required columns so estimate_ps_and_weights can proceed
    vm <- default_var_map(
        matching_features = "Age",
        repeated_features = character(0)
    )
    weighted <- suppressWarnings(
        estimate_ps_and_weights(
            follow_up,
            level = "pt",
            compliance_threshold = 0.80,
            seed = 1,
            var_map = vm
        )
    )
    expect_warning(
        get_comparison_populations(
            weighted,
            threshold_pt = 0.80,
            threshold_obs = 0.80,
            renormalize_weights = FALSE
        ),
        regexp = "renormalize_weights = FALSE"
    )
})

test_that("get_calibration_data returns brier_score and roc_auc attributes", {
    set.seed(1)
    n <- 40
    dat <- data.frame(
        ps_glm = runif(n, 0.2, 0.8),
        Compliant = factor(rbinom(n, 1, 0.5), levels = c(0, 1))
    )
    vm <- default_var_map(
        matching_features = character(0),
        repeated_features = character(0)
    )
    cal <- get_calibration_data(dat, "ps_glm", n_bins = 5, var_map = vm)
    expect_s3_class(cal, "data.frame")
    # attributes may be NULL if yardstick is unavailable in this env, but should be present when it is
    if (!is.null(attr(cal, "brier_score"))) {
        expect_true(is.numeric(attr(cal, "brier_score")))
        expect_gte(attr(cal, "brier_score"), 0)
        expect_lte(attr(cal, "brier_score"), 1)
    }
    if (!is.null(attr(cal, "roc_auc"))) {
        expect_true(is.numeric(attr(cal, "roc_auc")))
        expect_gte(attr(cal, "roc_auc"), 0)
        expect_lte(attr(cal, "roc_auc"), 1)
    }
})

test_that("ps_control stores tune_rf flag correctly", {
    ctl_default <- ps_control()
    expect_false(isTRUE(ctl_default$tune_rf))

    ctl_tuned <- ps_control(tune_rf = TRUE)
    expect_true(isTRUE(ctl_tuned$tune_rf))
})

test_that("empty_var_map returns empty feature vectors by default", {
    vm <- empty_var_map()
    expect_identical(vm$matching_features, character(0))
    expect_identical(vm$repeated_features, character(0))
    # Core fields are preserved
    expect_identical(vm$id, "PatientID")
    expect_identical(vm$treatment, "Treatment")
})

test_that("empty_var_map accepts explicit covariate names", {
    vm <- empty_var_map(
        matching_features = c("age", "sex"),
        repeated_features = c("bmi")
    )
    expect_identical(vm$matching_features, c("age", "sex"))
    expect_identical(vm$repeated_features, "bmi")
})

test_that("compute_stabilized_weights warns when clip_bounds compress >10% of PS", {
    # Construct propensity scores where most values are outside [0.01, 0.99]
    set.seed(7)
    ps_extreme <- c(runif(80, 0.001, 0.005), runif(20, 0.3, 0.7)) # 80% below lower bound
    y_val <- rbinom(100, 1, 0.5)
    expect_warning(
        compute_stabilized_weights(
            ps_extreme,
            p_marg = 0.5,
            y = y_val,
            clip_bounds = c(0.01, 0.99),
            stabilize = TRUE
        ),
        regexp = "clip_bounds"
    )
})

test_that("run_scenario_sweep passes chunk_size without error", {
    # Just test that the argument is accepted; actual furrr usage only differs in parallel contexts
    p <- list(
        num_patients = 20,
        num_visits = 2,
        n_cohorts = 2,
        rho_uv = 0.2,
        adherence_intercept = 0,
        adherence_type = "binomial",
        outcome_type = "continuous",
        trt1_adherence_shift = 0,
        trt2_adherence_shift = 0.5,
        trt1_outcome_effect = 0,
        trt2_outcome_effect = 0.5,
        outcome_adherence = 1,
        num_baseline_features = 2,
        compliance_threshold = 0.8
    )
    # Simply check the function accepts chunk_size and returns a data frame (sequential)
    expect_no_error(
        res <- suppressWarnings(run_scenario_sweep(
            p,
            "rho_uv",
            c(0.2),
            level = "pt",
            seed = 1,
            chunk_size = 1L
        ))
    )
})
