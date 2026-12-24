# tests/testthat/test-corrections.R
# ---------------------------------------------------------------------------
# Test suite for ML-PS R package corrections.
# Fast unit tests, namespace checks, input validation tests, and NEWS/CITATION checks.
# Slow simulation tests have been relocated to test-z-simulations.R.
# ---------------------------------------------------------------------------

library(testthat)
library(MLPScore)

# Enable test mode for fast model training in tests
options(MLPScore.test_mode = TRUE)

# ===========================================================================
# Phase 1 — P0 correctness fixes
# ===========================================================================

test_that("P1-1b: ConcurrentMedication is in default_var_map$repeated_features", {
    vm <- default_var_map()
    expect_true(
        "ConcurrentMedication" %in% vm$repeated_features,
        info = "default_var_map$repeated_features should include 'ConcurrentMedication'"
    )
})


test_that("P1-5: plot_bias_vs_confounding_pt through plot_bias_vs_adherence_obs exist", {
    for (f in c(
        "plot_bias_vs_confounding_pt",
        "plot_bias_vs_confounding_obs",
        "plot_bias_vs_adherence_pt",
        "plot_bias_vs_adherence_obs"
    )) {
        expect_true(
            exists(f, where = asNamespace("MLPScore")),
            info = paste(f, "does not exist")
        )
    }
})

test_that("P1-5b: plot_calibration_multi exists", {
    expect_true(
        exists("plot_calibration_multi", where = asNamespace("MLPScore")),
        info = "plot_calibration_multi does not exist"
    )
})


test_that("P2-3: generate_params_grid output is consumable by read_sim_params", {
    grid <- generate_params_grid(
        rho_range = c(0.2, 0.5),
        adherence_intercept_range = c(-1, 0),
        other_params = list(num_patients = 100, num_visits = 5)
    )
    expect_true(
        (is.data.frame(grid) &&
            all(c("scenario_id", "Parameter", "Value") %in% names(grid))) ||
            (is.list(grid) &&
                !is.data.frame(grid) &&
                all(sapply(grid, is.list))),
        info = paste("generate_params_grid returns:", class(grid))
    )
})


test_that("P2-4c: print.mlpscore_diagnostics exists", {
    expect_true(
        exists("print.mlpscore_diagnostics", where = asNamespace("MLPScore")),
        info = "print.mlpscore_diagnostics method not found"
    )
})


test_that("P3-1: adherence_trial dataset exists", {
    expect_true(
        "adherence_trial" %in% data(package = "MLPScore")$results[, "Item"],
        info = "adherence_trial dataset not found in package data"
    )
})

test_that("P3-1b: run_real_data_analysis exists", {
    expect_true(
        exists("run_real_data_analysis", where = asNamespace("MLPScore")),
        info = "run_real_data_analysis wrapper not found"
    )
})

test_that("P3-2c: inst/CITATION exists", {
    cit_path <- system.file("CITATION", package = "MLPScore")
    if (!file.exists(cit_path)) {
        cit_path <- "inst/CITATION"
    }
    if (!file.exists(cit_path)) {
        cit_path <- "../../inst/CITATION"
    }
    if (!file.exists(cit_path)) {
        cit_path <- "../../../inst/CITATION"
    }
    expect_true(
        file.exists(cit_path),
        info = "inst/CITATION not found"
    )
})

test_that("P4-1: fit_ps_models_crossfit runs successfully", {
    skip_on_cran()
    set.seed(2026)
    p <- list(num_patients = 20, num_visits = 2, n_cohorts = 3)
    dat <- run_simulation(p, seed = 2026)

    vm <- default_var_map()
    ps_vars <- c(vm$treatment, vm$matching_features)
    ps_formula <- as.formula(paste(
        "Compliant ~",
        paste(ps_vars, collapse = " + ")
    ))
    ps_recipe <- recipes::recipe(ps_formula, data = dat) %>%
        recipes::step_dummy(recipes::all_nominal_predictors())

    preds <- suppressWarnings(fit_ps_models_crossfit(
        fit_dat = dat,
        ps_outcome_col = "Compliant",
        ps_vars = ps_vars,
        ps_recipe = ps_recipe,
        baseline_recipe = NULL,
        n_folds = 2,
        var_map = vm,
        is_test_mode = TRUE,
        ps_target = "completer"
    ))
    expect_s3_class(preds, "data.frame")
    expect_true(all(
        c("ps_glm", "ps_baseline", "ps_gbm", "ps_xgb", "ps_rf", "ps_twang") %in%
            names(preds)
    ))
})

test_that("P4-1b: fit_ps_models_crossfit works with ps_target = 'treatment'", {
    skip_on_cran()
    set.seed(2026)
    p <- list(num_patients = 20, num_visits = 2, n_cohorts = 2)
    dat <- run_simulation(p, seed = 2026)

    vm <- default_var_map()
    # P(Treatment = 1 | Covariates)
    dat$trt_binary <- factor(
        ifelse(dat[[vm$treatment]] == levels(dat[[vm$treatment]])[2], 1, 0),
        levels = c(0, 1)
    )

    ps_vars <- vm$matching_features
    ps_formula <- as.formula(paste(
        "trt_binary ~",
        paste(ps_vars, collapse = " + ")
    ))
    ps_recipe <- recipes::recipe(ps_formula, data = dat) %>%
        recipes::step_dummy(recipes::all_nominal_predictors())

    preds <- suppressWarnings(fit_ps_models_crossfit(
        fit_dat = dat,
        ps_outcome_col = "trt_binary",
        ps_vars = ps_vars,
        ps_recipe = ps_recipe,
        baseline_recipe = NULL,
        n_folds = 2,
        var_map = vm,
        is_test_mode = TRUE,
        ps_target = "treatment"
    ))
    expect_s3_class(preds, "data.frame")
    expect_true(all(
        c("ps_glm", "ps_baseline", "ps_gbm", "ps_xgb", "ps_rf", "ps_twang") %in%
            names(preds)
    ))
})

test_that("P4-2: fit_outcome_model runs successfully", {
    skip_on_cran()
    dat <- data.frame(
        PatientID = paste0("P", 1:20),
        Treatment = factor(rep(c("Control", "Active"), 10)),
        Outcome = rnorm(20),
        w_glm = runif(20, 0.5, 2.0)
    )
    vm <- default_var_map()
    # Unweighted standard model
    m_unweighted <- fit_outcome_model(
        data = dat,
        formula_rhs = "Treatment",
        var_map = vm,
        is_binary = FALSE
    )
    expect_s3_class(m_unweighted, "lm")

    # Weighted survey model
    m_weighted <- fit_outcome_model(
        data = dat,
        formula_rhs = "Treatment",
        var_map = vm,
        is_binary = FALSE,
        weight_col = "w_glm"
    )
    expect_s3_class(m_weighted, "svyglm")
})
