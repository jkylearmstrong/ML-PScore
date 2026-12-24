# tests/testthat/test-var-map-flowthrough.R
# ---------------------------------------------------------------------------
# Tests for non-linear & feedback var_map flow-through and oracle GLM support
# ---------------------------------------------------------------------------

library(testthat)
library(MLPScore)

test_that("default_var_map and validate_var_map accept NL_* and feedback columns", {
    vm <- default_var_map(
        matching_features = c(
            "Age",
            "GenderRef",
            "NL_Age",
            "NL_DiseaseSeverity"
        ),
        repeated_features = c(
            "ConcurrentMedication",
            "SymptomScore",
            "FB_Adherence"
        )
    )
    expect_silent(validate_var_map(vm))
    expect_contains(vm$matching_features, c("NL_Age", "NL_DiseaseSeverity"))
    expect_contains(vm$repeated_features, "FB_Adherence")
})

test_that("ps_control accepts and stores oracle_vars", {
    ctrl <- ps_control(oracle_vars = c("Age", "NL_Age", "Age:DiseaseSeverity"))
    expect_equal(ctrl$oracle_vars, c("Age", "NL_Age", "Age:DiseaseSeverity"))

    resolved <- MLPScore:::resolve_ps_control(oracle_vars = c("Age", "NL_Age"))
    expect_equal(resolved$oracle_vars, c("Age", "NL_Age"))
})

test_that("estimate_ps_and_weights supports oracle_vars fitting when specified", {
    dat <- make_minimal_weighted_dat(n = 30)
    dat$NL_Age <- (dat$Age - 50)^2 / 100

    vm <- default_var_map(matching_features = c("Age", "NL_Age", "GenderRef"))
    ctrl <- ps_control(
        test_mode = TRUE,
        oracle_vars = c("Age", "NL_Age", "GenderRef")
    )

    res <- estimate_ps_and_weights(
        dat = dat,
        level = "obs",
        var_map = vm,
        control = ctrl
    )

    expect_true("ps_oracle" %in% names(res))
    expect_true("w_oracle" %in% names(res))
    expect_true(all(!is.na(res$ps_oracle)))
    expect_true(all(!is.na(res$w_oracle)))
})
