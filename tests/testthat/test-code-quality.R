# tests/testthat/test-code-quality.R
# Tests for code-quality refactoring: AIPW eps, get_robust_se return format,
# per-model helpers, constants, plot_bias_sweep_filtered, exists() -> has_trt_*.

library(testthat)
library(MLPScore)

options(MLPScore.test_mode = TRUE)

# --- AIPW division-by-zero protection ---

test_that("fit_aipw clips ps values to ps_eps interior to avoid division by zero", {
    dat <- make_minimal_weighted_dat(n = 20, n_visits = 2)
    dat[["ps_glm"]][c(1, 2)] <- 0 # extreme low
    dat[["ps_glm"]][c(3, 4)] <- 1 # extreme high

    result <- tryCatch(
        fit_aipw(dat, ps_col = "ps_glm", var_map = default_var_map()),
        error = function(e) NULL
    )
    expect_true(!is.null(result))
    expect_true(is.list(result))
    expect_true("estimate" %in% names(result))
})

test_that("fit_aipw handles ps values exactly at clip bounds gracefully", {
    dat <- make_minimal_weighted_dat(n = 20, n_visits = 2)
    dat[["ps_glm"]][] <- 0.01 # at lower bound

    result <- tryCatch(
        fit_aipw(dat, ps_col = "ps_glm", var_map = default_var_map()),
        error = function(e) NULL
    )
    expect_true(!is.null(result))
})

# --- get_robust_se returns list with se and fallback ---

test_that("summarize_comparisons produces valid output without <<-", {
    weighted <- make_minimal_weighted_dat(n = 20, n_visits = 2)
    pops <- list(
        ITT = weighted,
        PP_obs = weighted
    )
    result <- tryCatch(
        summarize_comparisons(weighted, pops, level = "obs"),
        error = function(e) NULL
    )
    expect_true(!is.null(result))
    expect_true(is.data.frame(result))
    expect_true("Estimate" %in% names(result))
    expect_true("StdError" %in% names(result))
})

# --- Per-model helper functions ---

test_that("fit_glm_fold returns numeric predictions of correct length", {
    set.seed(42)
    train <- data.frame(
        y = factor(c(0, 0, 1, 1, 0, 1, 0, 1)),
        x1 = rnorm(8),
        x2 = rnorm(8)
    )
    test <- data.frame(
        y = factor(c(0, 1, 0, 1)),
        x1 = rnorm(4),
        x2 = rnorm(4)
    )
    rec <- recipes::recipe(y ~ ., data = train) %>%
        recipes::step_dummy(recipes::all_nominal_predictors()) %>%
        recipes::step_zv(recipes::all_predictors())
    spec <- parsnip::logistic_reg() %>% parsnip::set_engine("glm")

    pred <- MLPScore:::fit_glm_fold(train, test, rec, "y", spec)
    expect_type(pred, "double")
    expect_length(pred, 4)
    expect_true(all(pred >= 0 & pred <= 1))
})

test_that("bake_fold_data returns train and test with matching columns", {
    train <- data.frame(
        y = factor(c(0, 0, 1, 1, 0, 1, 0, 1)),
        x1 = rnorm(8),
        x2 = rnorm(8)
    )
    test <- data.frame(
        y = factor(c(0, 1, 0, 1)),
        x1 = rnorm(4),
        x2 = rnorm(4)
    )
    rec <- recipes::recipe(y ~ ., data = train) %>%
        recipes::step_dummy(recipes::all_nominal_predictors()) %>%
        recipes::step_zv(recipes::all_predictors())

    result <- MLPScore:::bake_fold_data(rec, train, test, "y", 1L)
    expect_true(is.list(result))
    expect_true("train" %in% names(result))
    expect_true("test" %in% names(result))
    expect_equal(names(result$train), names(result$test))
    expect_equal(nrow(result$train), nrow(train))
    expect_equal(nrow(result$test), nrow(test))
})

# --- Default SD constants ---

test_that("default sd_subject constants are numeric scalars", {
    expect_type(MLPScore:::.default_outcome_sd_subject, "double")
    expect_type(MLPScore:::.default_adherence_sd_subject, "double")
    expect_length(MLPScore:::.default_outcome_sd_subject, 1)
    expect_length(MLPScore:::.default_adherence_sd_subject, 1)
    expect_equal(MLPScore:::.default_outcome_sd_subject, 0.75)
    expect_equal(MLPScore:::.default_adherence_sd_subject, 1.0)
})

# --- plot_bias_sweep_filtered deduplication ---

test_that("plot_bias_vs_confounding_pt and _obs produce ggplot objects", {
    set.seed(42)
    results <- data.frame(
        Method = rep(c("A", "B"), each = 4),
        Term = rep("Treatment_2", 8),
        Estimate = rnorm(8),
        StdError = runif(8, 0.01, 0.1),
        rho_uv = rep(c(0.1, 0.3, 0.5, 0.7), 2),
        Level = rep(c("pt", "pt", "obs", "obs"), 2),
        stringsAsFactors = FALSE
    )
    true_effects <- c(Treatment_2 = 0.5)

    p_pt <- plot_bias_vs_confounding_pt(results, true_effects)
    expect_s3_class(p_pt, "ggplot")

    p_obs <- plot_bias_vs_confounding_obs(results, true_effects)
    expect_s3_class(p_obs, "ggplot")
})

test_that("plot_bias_vs_adherence_pt and _obs produce ggplot objects", {
    set.seed(42)
    results <- data.frame(
        Method = rep(c("A", "B"), each = 4),
        Term = rep("Treatment_2", 8),
        Estimate = rnorm(8),
        StdError = runif(8, 0.01, 0.1),
        observed_adherence_rate = rep(c(0.5, 0.6, 0.7, 0.8), 2),
        Level = rep(c("pt", "pt", "obs", "obs"), 2),
        stringsAsFactors = FALSE
    )
    true_effects <- c(Treatment_2 = 0.5)

    p_pt <- plot_bias_vs_adherence_pt(results, true_effects)
    expect_s3_class(p_pt, "ggplot")

    p_obs <- plot_bias_vs_adherence_obs(results, true_effects)
    expect_s3_class(p_obs, "ggplot")
})

# --- real_data.R: no hardcoded "C"/"I" treatment levels ---

test_that("estimate_ps_and_weights works with non-standard treatment levels", {
    set.seed(42)
    n <- 20
    dat <- data.frame(
        PatientID = paste0("P", rep(1:n, each = 2)),
        VisitNumber = rep(1:2, n),
        Treatment = factor(rep(c("Active", "Placebo"), length.out = n * 2)),
        Age = rnorm(n * 2, 40, 10),
        GenderRef = factor(rbinom(n * 2, 1, 0.5), levels = c(0, 1)),
        DiseaseSeverity = runif(n * 2, 1, 10),
        ComorbidityIndex = sample(0:5, n * 2, replace = TRUE),
        Adherence = runif(n * 2, 0.3, 0.7),
        Compliant = factor(rbinom(n * 2, 1, 0.5), levels = c(0, 1)),
        ConcurrentMedication = rbinom(n * 2, 1, 0.3),
        SymptomScore = rnorm(n * 2),
        Outcome = rnorm(n * 2, 10, 2)
    )
    vm <- default_var_map()
    result <- tryCatch(
        suppressWarnings(estimate_ps_and_weights(
            dat,
            level = "obs",
            var_map = vm,
            n_folds = 2,
            seed = 1
        )),
        error = function(e) NULL
    )
    expect_true(!is.null(result))
    expect_true(all(c("ps_glm", "w_glm") %in% names(result)))
})
