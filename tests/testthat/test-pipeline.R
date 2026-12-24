library(testthat)

options(MLPScore.test_mode = TRUE)

test_that("summarize_comparisons works with level='pt'", {
    params <- list(
        num_patients = 50,
        num_visits = 3,
        adherence_intercept = -0.5,
        trt1_adherence_shift = 0,
        trt2_adherence_shift = -0.1,
        trt3_adherence_shift = -0.2,
        adherence_age = 0.01,
        adherence_male = -0.1,
        adherence_time_trend = 0.05,
        adherence_lag_comp = 0.8,
        adherence_sd_subject = 1.0,
        outcome_intercept = 10,
        trt1_outcome_effect = 0,
        trt2_outcome_effect = 1,
        trt3_outcome_effect = 2,
        outcome_adherence = 1,
        outcome_time_trend = 0.1,
        outcome_sd_subject = 1.0,
        outcome_sd_error = 1.0,
        outcome_type = "continuous",
        rho_uv = 0.5
    )

    sim_dat <- suppressWarnings(run_simulation(params, seed = 123))
    weighted_dat <- suppressWarnings(estimate_ps_and_weights(
        sim_dat,
        level = "pt"
    ))
    pops <- get_comparison_populations(weighted_dat)
    results <- suppressWarnings(summarize_comparisons(
        weighted_dat,
        pops,
        level = "pt"
    ))

    expect_true("Level" %in% colnames(results))
    expect_true("observed_adherence_rate" %in% colnames(results))
    expect_true(all(results$Level == "pt"))
    expect_false("PP_pt" %in% results$Method)
    expect_true("Naive_unweighted" %in% results$Method)
    expect_true("PS_twang" %in% results$Method)

    expect_true(all(results$observed_adherence_rate > 0.5))
})

test_that("summarize_comparisons works with level='obs'", {
    params <- list(
        num_patients = 50,
        num_visits = 3,
        adherence_intercept = -0.5,
        trt1_adherence_shift = 0,
        trt2_adherence_shift = -0.1,
        trt3_adherence_shift = -0.2,
        adherence_age = 0.01,
        adherence_male = -0.1,
        adherence_time_trend = 0.05,
        adherence_lag_comp = 0.8,
        adherence_sd_subject = 1.0,
        outcome_intercept = 10,
        trt1_outcome_effect = 0,
        trt2_outcome_effect = 1,
        trt3_outcome_effect = 2,
        outcome_adherence = 1,
        outcome_time_trend = 0.1,
        outcome_sd_subject = 1.0,
        outcome_sd_error = 1.0,
        outcome_type = "continuous",
        rho_uv = 0.5
    )

    sim_dat <- suppressWarnings(run_simulation(params, seed = 456))
    weighted_dat <- suppressWarnings(estimate_ps_and_weights(
        sim_dat,
        level = "obs"
    ))
    pops <- get_comparison_populations(weighted_dat)
    results <- suppressWarnings(summarize_comparisons(
        weighted_dat,
        pops,
        level = "obs"
    ))

    expect_true(all(results$Level == "obs"))
    expect_true("observed_adherence_rate" %in% colnames(results))
    expect_false("PP_obs" %in% results$Method)
    expect_true("Naive_unweighted" %in% results$Method)
})

test_that("run_scenario_sweep works", {
    params <- list(
        num_patients = 30,
        num_visits = 2,
        adherence_intercept = -0.5,
        trt1_adherence_shift = 0,
        trt2_adherence_shift = -0.1,
        trt3_adherence_shift = -0.2,
        adherence_age = 0.01,
        adherence_male = -0.1,
        adherence_time_trend = 0.05,
        adherence_lag_comp = 0.8,
        adherence_sd_subject = 1.0,
        outcome_intercept = 10,
        trt1_outcome_effect = 0,
        trt2_outcome_effect = 1,
        trt3_outcome_effect = 2,
        outcome_adherence = 1,
        outcome_time_trend = 0.1,
        outcome_sd_subject = 1.0,
        outcome_sd_error = 1.0,
        outcome_type = "continuous",
        rho_uv = 0
    )

    sweep_results <- suppressWarnings(run_scenario_sweep(
        params,
        "rho_uv",
        c(0, 0.5),
        level = "pt"
    ))
    expect_true("rho_uv" %in% colnames(sweep_results))
    expect_true("observed_adherence_rate" %in% colnames(sweep_results))
    expect_equal(unique(sweep_results$rho_uv), c(0, 0.5))
})

test_that("read_sim_params handles various formats, descriptions, logicals, and blank rows", {
    # 1. Test basic conversion, string preservation, blanks and NA values
    df1 <- data.frame(
        Parameter = c(
            "num_patients",
            "num_visits",
            "rho_uv",
            "adherence_intercept",
            "outcome_type"
        ),
        Value = c("100", "5", "NA", "", "continuous"),
        stringsAsFactors = FALSE
    )
    testthat::local_mocked_bindings(
        read_excel = function(path, ...) df1,
        .package = "readxl"
    )
    params1 <- read_sim_params("dummy_path.xlsx")
    expect_false("rho_uv" %in% names(params1))
    expect_false("adherence_intercept" %in% names(params1))
    expect_equal(params1$num_patients, 100)
    expect_equal(params1$outcome_type, "continuous")

    # 2. Test description columns and trailing blank rows
    df2 <- data.frame(
        `Parameter description` = c(
            "Description 1",
            "Description 2",
            "Empty row description",
            NA,
            "Another description"
        ),
        Parameter = c("num_patients", "num_visits", "", NA, "outcome_type"),
        Value = c("250", "3", "NA", NA, "continuous"),
        check.names = FALSE,
        stringsAsFactors = FALSE
    )
    testthat::local_mocked_bindings(
        read_excel = function(path, ...) df2,
        .package = "readxl"
    )
    params2 <- read_sim_params("dummy_path.xlsx")
    expect_false("" %in% names(params2))
    expect_false(any(is.na(names(params2))))
    expect_equal(params2$num_patients, 250)
    expect_equal(params2$num_visits, 3)
    expect_equal(params2$outcome_type, "continuous")

    # 3. Test case-insensitive logical values
    df3 <- data.frame(
        Parameter = c("empirical", "adherence_override", "other_logical"),
        Value = c("true", "yes", "FALSE"),
        stringsAsFactors = FALSE
    )
    testthat::local_mocked_bindings(
        read_excel = function(path, ...) df3,
        .package = "readxl"
    )
    params3 <- read_sim_params("dummy_path.xlsx")
    expect_true(params3$empirical)
    expect_true(params3$adherence_override)
    expect_equal(params3$other_logical, "FALSE") # not in bool_params list
})

test_that("estimate_ps_and_weights handles degenerate compliance", {
    # Prepare dummy data
    sim_dat <- data.frame(
        PatientID = paste0("P", 1:10),
        VisitNumber = 1,
        Treatment = factor(rep("Treatment_1", 10)),
        Age = 50,
        GenderMale = factor(rep(1, 10)),
        DiseaseSeverity = 5,
        ComorbidityIndex = 2,
        Adherence = 1,
        Compliant = factor(rep(1, 10), levels = c(0, 1)),
        Outcome = 10
    )
    sim_dat_2 <- sim_dat
    sim_dat_2$VisitNumber <- 2
    sim_dat <- rbind(sim_dat, sim_dat_2)

    result <- estimate_ps_and_weights(sim_dat, level = "obs")
    expect_true("ps_twang" %in% names(result))
    expect_true("w_twang" %in% names(result))
    expect_true(all(result$ps_twang == 1))
    expect_true(all(result$w_twang == 1))
})

test_that("estimate_ps_and_weights uses a constant marginal treatment probability at obs level", {
    demo <- generate_patient_data_demographic(
        num_patients = 20,
        n_cohorts = 2,
        seed = 123
    )
    dat <- generate_patient_data_follow_up(demo, num_visits = 2, seed = 456)

    dropped_id <- as.character(dat$PatientID[
        dat$Treatment == levels(dat$Treatment)[2] & dat$VisitNumber == 2
    ][1])
    dat <- dat[!(dat$PatientID == dropped_id & dat$VisitNumber == 2), ]

    weighted <- suppressWarnings(estimate_ps_and_weights(
        dat,
        level = "obs",
        ps_target = "treatment",
        seed = 789
    ))

    trt_ref <- sort(unique(as.character(weighted$Treatment)))[1]
    expected_p_marg <- mean(as.integer(
        as.character(weighted$Treatment) != trt_ref
    ))

    expect_equal(dplyr::n_distinct(weighted$p_marg), 1L)
    expect_equal(weighted$p_marg[[1]], expected_p_marg)
})

test_that("Plotting functions work", {
    results <- data.frame(
        Method = c("ITT", "PS_glm", "Naive_unweighted"),
        Term = "Treatment_2",
        Estimate = c(1.2, 1.1, 1.2),
        StdError = 0.1,
        Level = "pt",
        observed_adherence_rate = 0.5
    )

    true_effects <- c(Treatment_2 = 1, Treatment_3 = 2)

    p1 <- plot_itt_vs_ps_pt(results, true_effects)
    expect_s3_class(p1, "ggplot")

    # Mocking some obs data for p3
    results_obs <- data.frame(
        Method = c("ITT", "PS_glm", "Naive_unweighted"),
        Term = "Treatment_2",
        Estimate = c(1.2, 1.1, 1.3),
        StdError = 0.1,
        Level = "obs",
        observed_adherence_rate = 0.45
    )

    p3 <- plot_pp_vs_ps_obs(results_obs, true_effects)
    expect_s3_class(p3, "ggplot")
    expect_equal(p3$data$Level[1], "obs")

    p_bias <- plot_bias_sweep(
        results,
        true_effects,
        x_var = "observed_adherence_rate"
    )
    expect_s3_class(p_bias, "ggplot")
    expect_true("Bias" %in% names(p_bias$data))
    expect_equal(unname(p_bias$data$Bias[1]), 0.2)
})

test_that("custom var_map works with summarize_comparisons", {
    sim_dat <- data.frame(
        MyPatientID = paste0("P", 1:10),
        MyVisit = 1,
        MyTreatment = factor(rep(c("Treatment_1", "Treatment_2"), 5)),
        MyOutcome = 10,
        MyAdherence = 1
    )

    my_map <- list(
        id = "MyPatientID",
        visit = "MyVisit",
        treatment = "MyTreatment",
        outcome = "MyOutcome",
        adherence = "MyAdherence",
        compliant = "MyAdherence",
        matching_features = character(0),
        repeated_features = character(0)
    )

    pops <- list(ITT = sim_dat)
    results <- suppressWarnings(summarize_comparisons(
        sim_dat,
        pops,
        level = "obs",
        var_map = my_map
    ))

    expect_true("Level" %in% colnames(results))
    expect_equal(unique(results$observed_adherence_rate), 1)
})

test_that("estimate_ps_and_weights handles string/character categorical variables in twang", {
    # Create a dummy dataset with character covariate 'site' (100 observations)
    set.seed(123)
    test_dat <- data.frame(
        PatientID = paste0("P", sprintf("%03d", rep(1:50, each = 2))),
        VisitNumber = rep(1:2, 50),
        Treatment = factor(rep(c("Treatment_1", "Treatment_2"), each = 50)),
        site = rep(c("Montreal", "Toronto"), 50), # String covariate
        Age = rnorm(100, 50, 10),
        GenderMale = factor(rbinom(100, 1, 0.5)),
        DiseaseSeverity = runif(100, 1, 10),
        ComorbidityIndex = sample(0:5, 100, replace = TRUE),
        Adherence = runif(100, 0, 1),
        Compliant = factor(rbinom(100, 1, 0.6), levels = c(0, 1)),
        Outcome = rnorm(100, 10, 2)
    )

    # Running estimate_ps_and_weights should not throw NA coercion errors in twang
    res <- suppressWarnings(estimate_ps_and_weights(test_dat, level = "obs"))
    expect_true("ps_twang" %in% colnames(res))
    expect_false(any(is.na(res$ps_twang)))
})

test_that("generate_patient_data_follow_up works with default models and parameters", {
    demo_data <- generate_patient_data_demographic(
        num_patients = 10,
        seed = 123
    )

    # Call generate_patient_data_follow_up with empty/default model lists
    res <- expect_error(
        generate_patient_data_follow_up(
            patient_data = demo_data,
            num_visits = 3,
            adherence_model = list(),
            outcome_model = list()
        ),
        NA
    )
    expect_true(is.data.frame(res))
    expect_equal(nrow(res), 30)
    expect_true(all(c("Adherence", "Compliant", "Outcome") %in% colnames(res)))
})


test_that("generate_patient_data_demographic guards cohorts and dynamically pads IDs", {
    expect_error(generate_patient_data_demographic(n_cohorts = 1))

    # Large cohort dynamic padding
    demo_large <- generate_patient_data_demographic(
        num_patients = 10005,
        seed = 123
    )
    expect_equal(demo_large$PatientID[1], "P00001")
    expect_equal(demo_large$PatientID[10005], "P10005")
})

test_that("generate_params_grid rejects non-scalar other_params", {
    expect_error(
        generate_params_grid(
            rho_range = c(0.1, 0.2),
            adherence_intercept_range = c(0, 1),
            other_params = list(scalar_val = 5, vec_val = c(1, 2))
        ),
        "must be scalars"
    )
})

test_that("get_calibration_data preserves ties correctly using cut instead of ntile", {
    set.seed(42)
    # 20 rows: 10 identical PS values of 0.2, 10 distinct values
    ps <- c(rep(0.2, 10), seq(0.3, 0.9, length.out = 10))
    df <- data.frame(
        Compliant = factor(c(rep(0, 10), rep(1, 10))),
        my_ps = ps
    )
    cal <- get_calibration_data(df, "my_ps", n_bins = 10)

    # The 10 identical PS values should all fall into the same bin (bin corresponding to 0.2)
    # Under ntile they'd be spread over multiple bins. With cut(), they should have mean_pred of 0.2.
    # Let's count how many bins have mean_pred around 0.2
    bins_at_0_2 <- cal %>% dplyr::filter(abs(mean_pred - 0.2) < 1e-7)
    expect_equal(nrow(bins_at_0_2), 1)
})

test_that("estimate_ps_and_weights clips only for weights and leaves PS predictions unbounded", {
    set.seed(123)
    # Generate data with high separation to force PS close to 0 or 1
    demo_data <- generate_patient_data_demographic(
        num_patients = 100,
        seed = 123
    )
    # Modify demo_data to create separation on Age while ensuring both compliance groups exist
    demo_data$Age <- ifelse(seq_len(100) %% 2 == 0, 50, -50)

    dat <- generate_patient_data_follow_up(
        patient_data = demo_data,
        num_visits = 2,
        adherence_model = list(intercept = 0, age = 5) # Heavy separation but both 0 and 1 exist
    )
    dat$Compliant <- factor(dat$Compliant, levels = c(0, 1))
    dat$Treatment <- factor(dat$Treatment)
    if ("GenderMale" %in% names(dat)) {
        dat$GenderMale <- factor(dat$GenderMale)
    }
    if ("GenderRef" %in% names(dat)) {
        dat$GenderRef <- factor(dat$GenderRef)
    }

    weighted <- suppressWarnings(estimate_ps_and_weights(dat, level = "obs"))

    # Verify PS predictions can remain unbounded and weights are still finite
    ps_cols <- grep("^ps_", names(weighted), value = TRUE)
    expect_true(any(vapply(
        ps_cols,
        function(col) {
            rng <- range(weighted[[col]], na.rm = TRUE)
            rng[1] < 0.01 || rng[2] > 0.99
        },
        logical(1)
    )))

    w_cols <- grep("^w_", names(weighted), value = TRUE)
    for (col in w_cols) {
        expect_false(any(is.infinite(weighted[[col]])))
        expect_false(any(is.na(weighted[[col]])))
    }
})

test_that("local seeding does not alter the global RNG state", {
    # 1. Store initial global state
    if (exists(".Random.seed", envir = .GlobalEnv)) {
        orig_seed <- get(".Random.seed", envir = .GlobalEnv)
    } else {
        runif(1)
        orig_seed <- get(".Random.seed", envir = .GlobalEnv)
    }

    # 2. Call a function that uses local seeding
    demo <- generate_patient_data_demographic(num_patients = 100, seed = 999)

    # 3. Check that the global state is identical
    expect_true(identical(get(".Random.seed", envir = .GlobalEnv), orig_seed))

    # 4. Call generate_patient_data_follow_up with a seed
    fup_df <- generate_patient_data_follow_up(
        patient_data = demo,
        num_visits = 2,
        seed = 888
    )

    # 5. Check that the global state is still identical
    expect_true(identical(get(".Random.seed", envir = .GlobalEnv), orig_seed))

    # 6. Call estimate_ps_and_weights with a seed
    weighted <- suppressWarnings(estimate_ps_and_weights(
        fup_df,
        level = "obs",
        seed = 777
    ))

    # 7. Check that the global state is still identical
    expect_true(identical(get(".Random.seed", envir = .GlobalEnv), orig_seed))
})

test_that("input validation halts on invalid values", {
    expect_error(generate_patient_data_demographic(num_patients = -10))
    expect_error(generate_patient_data_demographic(num_patients = "ten"))
    expect_error(generate_patient_data_demographic(
        gender_levels = character(0)
    ))
    expect_error(generate_patient_data_demographic(gender_levels = c("M", "")))

    demo <- generate_patient_data_demographic(num_patients = 10)
    expect_error(generate_patient_data_follow_up(demo, num_visits = -5))
    expect_error(generate_patient_data_follow_up(demo, rho_uv = 1.5))
    expect_error(generate_patient_data_follow_up(
        demo,
        compliance_threshold = -0.1
    ))
})

test_that("fit_ps_covariate_adjustment fits a glmer model for binary outcomes", {
    demo <- generate_patient_data_demographic(
        num_patients = 100,
        n_cohorts = 2,
        seed = 123
    )
    fup_df <- generate_patient_data_follow_up(
        patient_data = demo,
        num_visits = 3,
        outcome_type = "binary",
        seed = 123
    )
    # Set ps_glm to a variable vector to avoid singular/rank-deficient warning fallback to glm
    set.seed(123)
    fup_df$ps_glm <- runif(nrow(fup_df), 0.2, 0.8)

    model <- suppressWarnings(fit_ps_covariate_adjustment(fup_df, "ps_glm"))
    expect_s4_class(model, "glmerMod")
})

test_that("weighted models in summarize_comparisons do not fit random effects", {
    demo <- generate_patient_data_demographic(num_patients = 50, seed = 123)
    fup_df <- generate_patient_data_follow_up(demo, num_visits = 3, seed = 123)
    weighted <- suppressWarnings(estimate_ps_and_weights(
        fup_df,
        level = "obs",
        seed = 123
    ))

    # Run summarize_comparisons
    pops <- get_comparison_populations(weighted)
    res <- suppressWarnings(summarize_comparisons(
        weighted,
        pops,
        level = "obs"
    ))

    # Check that weighted methods were computed and have StdError values (no lme4 failures)
    expect_true(all(
        c("ITT", "Naive_unweighted", "PS_glm", "PS_gbm") %in% res$Method
    ))
    expect_true(all(!is.na(res$StdError)))
})

test_that("run_sensitivity_trimming handles reversed bounds correctly", {
    demo <- generate_patient_data_demographic(num_patients = 50, seed = 123)
    fup_df <- generate_patient_data_follow_up(demo, num_visits = 3, seed = 123)
    weighted <- suppressWarnings(estimate_ps_and_weights(
        fup_df,
        level = "obs",
        seed = 123
    ))
    pops <- get_comparison_populations(weighted)

    # reversed moderate bounds: c(0.99, 0.01) instead of c(0.01, 0.99)
    trim_levels_rev <- list(
        none = c(0, 1),
        moderate = c(0.99, 0.01)
    )
    res <- suppressWarnings(run_sensitivity_trimming(
        weighted,
        pops,
        level = "obs",
        trim_levels = trim_levels_rev
    ))
    expect_true(nrow(res) > 0)
    expect_true(all(!is.na(res$StdError)))
})

test_that("plotting functions handle empty data gracefully and S3 generic plot methods work", {
    # Empty check
    p_empty <- plot_estimates_helper(
        data.frame(),
        list(Treatment_2 = 0.5),
        level_filter = "pt"
    )
    expect_s3_class(p_empty, "ggplot")

    p_bias_empty <- plot_bias_sweep(
        data.frame(),
        list(Treatment_2 = 0.5),
        "rho_uv"
    )
    expect_s3_class(p_bias_empty, "ggplot")

    p_diags_empty <- plot_ps_diagnostics(NULL, type = "love")
    expect_s3_class(p_diags_empty, "ggplot")

    # S3 Generic Plotting
    # 1. Calibration
    cal <- data.frame(mean_pred = c(0.1, 0.2), observed_rate = c(0.12, 0.22))
    class(cal) <- c("mlpscore_calibration", class(cal))
    p_cal <- plot(cal)
    expect_s3_class(p_cal, "ggplot")

    # 2. Diagnostics
    diags <- list(
        SMD = data.frame(
            Variable = c("Age"),
            Unweighted = c(0.1),
            w_glm = c(0.02)
        ),
        Overlap = data.frame(
            PS = c(0.4, 0.5),
            Compliant = c(0, 1),
            Method = c("GLM", "GLM")
        ),
        ESS = data.frame(Method = c("w_glm"), ESS = c(45), Original_N = c(50))
    )
    class(diags) <- c("mlpscore_diagnostics", class(diags))
    p_love <- plot(diags, type = "love")
    expect_s3_class(p_love, "ggplot")
    p_overlap <- plot(diags, type = "overlap")
    expect_s3_class(p_overlap, "ggplot")
    p_ess <- plot(diags, type = "ess")
    expect_s3_class(p_ess, "ggplot")

    # 3. Sweep
    sweep_df <- data.frame(
        Estimate = c(0.4, 0.5),
        StdError = c(0.1, 0.1),
        Term = c("Treatment_2", "Treatment_2"),
        Method = c("PS_glm", "PS_glm"),
        rho_uv = c(0, 0.5)
    )
    class(sweep_df) <- c("mlpscore_sweep", class(sweep_df))
    p_sweep <- plot(
        sweep_df,
        true_effects = c(Treatment_2 = 0.5),
        x_var = "rho_uv"
    )
    expect_s3_class(p_sweep, "ggplot")
})

test_that("run_per_protocol_analysis works correctly across multiple cutoffs", {
    set.seed(2026)
    p <- list(
        num_patients = 30,
        num_visits = 2,
        n_cohorts = 2,
        rho_uv = 0.4,
        adherence_intercept = 1.0,
        outcome_type = "continuous",
        adherence_type = "binomial",
        compliance_threshold = 0.8
    )
    dat <- suppressWarnings(run_simulation(p, seed = 2026))

    # Check that it runs for multiple cutoffs, default level='pt', default ps_target='completer'
    res <- suppressWarnings(run_per_protocol_analysis(
        dat,
        cutoffs = c(0.75, 0.85),
        level = "pt",
        seed = 123
    ))
    expect_true(is.list(res))
    expect_equal(names(res), c("cutoff_0.75", "cutoff_0.85"))
    expect_equal(res$cutoff_0.75$cutoff, 0.75)
    expect_equal(res$cutoff_0.85$cutoff, 0.85)

    # Check that weighted data and results are returned and valid
    expect_true(is.data.frame(res$cutoff_0.75$weighted_data))
    expect_true(is.data.frame(res$cutoff_0.75$results))
    expect_true(all(
        c("Method", "Term", "Estimate", "StdError") %in%
            names(res$cutoff_0.75$results)
    ))

    # Check that it works for level='obs' and ps_target='treatment'
    res_obs <- suppressWarnings(run_per_protocol_analysis(
        dat,
        cutoffs = c(0.8),
        level = "obs",
        ps_target = "treatment",
        seed = 456
    ))
    expect_equal(names(res_obs), "cutoff_0.8")
    expect_true(is.data.frame(res_obs$cutoff_0.8$results))

    # Test error cases for invalid cutoffs
    expect_error(
        run_per_protocol_analysis(dat, cutoffs = c(-0.1)),
        "cutoffs must be"
    )
    expect_error(
        run_per_protocol_analysis(dat, cutoffs = c(1.2)),
        "cutoffs must be"
    )
    expect_error(
        run_per_protocol_analysis(dat, cutoffs = numeric(0)),
        "cutoffs must be"
    )
})

test_that("run_real_data_analysis NA covariate handling", {
    data(adherence_trial, package = "MLPScore", envir = environment())
    dat <- adherence_trial
    dat$age <- NA_real_
    dat$ConcurrentMedication <- rep(c(0, 1), length.out = nrow(dat))
    dat$SymptomScore <- rnorm(nrow(dat))
    suppressWarnings(expect_warning(
        run_real_data_analysis(dat, seed = 1, drop_na_outcomes = TRUE),
        "NA|missing|excluded"
    ))
})

test_that("get_calibration_data_multi and S3 plot/print work", {
    df <- data.frame(
        Compliant = factor(rep(c(0, 1), each = 10)),
        ps_glm = runif(20),
        ps_gbm = runif(20)
    )
    cal <- get_calibration_data_multi(df)
    expect_true(inherits(cal, "mlpscore_calibration_multi"))
    expect_true("Method" %in% names(cal))

    # test S3 print
    out <- capture.output(print(cal))
    expect_true(any(grepl("Multi-Method Calibration", out)))

    # test S3 plot
    p <- plot(cal)
    expect_s3_class(p, "ggplot")
})

test_that("summarize_comparisons NA ID warning is triggered", {
    df <- data.frame(
        PatientID = c(NA, "P1", "P2"),
        VisitNumber = c(1, 1, 1),
        Treatment = factor(c("A", "A", "B")),
        Outcome = c(1, 2, 3),
        Adherence = c(1, 1, 1),
        Compliant = factor(c(1, 1, 1), levels = c(0, 1)),
        w_glm = c(1, 1, 1)
    )
    pops <- list(ITT = df, PP_obs = df)
    suppressWarnings(expect_warning(
        summarize_comparisons(df, pops, level = "obs"),
        "NA patient ID removed"
    ))
})
