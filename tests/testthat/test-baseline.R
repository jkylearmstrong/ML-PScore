# tests/testthat/test-baseline.R
# ---------------------------------------------------------------------------
# Task 0.1 — Baseline outputs
# Verifies that the deterministic regression baseline file exists.
# ---------------------------------------------------------------------------

library(testthat)

test_that("baseline pre_fix.rds exists", {
    baseline_path <- file.path("tests", "baseline_outputs", "pre_fix.rds")
    if (!file.exists(baseline_path)) {
        baseline_path <- file.path("..", "baseline_outputs", "pre_fix.rds")
    }
    if (!file.exists(baseline_path)) {
        baseline_path <- "baseline_outputs/pre_fix.rds"
    }
    expect_true(
        file.exists(baseline_path),
        info = paste(
            "pre_fix.rds not found. Generate it by running:",
            "source('tests/baseline_outputs/generate_baseline.R')"
        )
    )
})

test_that("baseline pre_fix.rds has expected structure", {
    baseline_path <- file.path("tests", "baseline_outputs", "pre_fix.rds")
    if (!file.exists(baseline_path)) {
        baseline_path <- file.path("..", "baseline_outputs", "pre_fix.rds")
    }
    if (!file.exists(baseline_path)) {
        baseline_path <- "baseline_outputs/pre_fix.rds"
    }
    skip_if_not(file.exists(baseline_path), "pre_fix.rds not generated yet")

    obj <- readRDS(baseline_path)
    expect_true(is.list(obj), info = "pre_fix.rds should be a named list")
    expected_names <- c(
        "weighted_data",
        "populations",
        "summary_df",
        "performance_metrics"
    )
    for (nm in expected_names) {
        expect_true(
            nm %in% names(obj),
            info = paste("pre_fix.rds missing component:", nm)
        )
    }
})
