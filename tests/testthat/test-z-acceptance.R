# tests/testthat/test-z-acceptance.R
# ---------------------------------------------------------------------------
# Quantitative acceptance tests (Task 4.2)
# These are slow simulation tests. Run locally with:
#   Sys.setenv(MLPSCORE_RUN_ACCEPTANCE = "true")
#   devtools::test(filter = "z-acceptance")
# ---------------------------------------------------------------------------

library(testthat)
library(MLPScore)

# Enable test mode if not run explicitly for full simulation checks
options(MLPScore.test_mode = TRUE)

test_that("acceptance: PS_glm bias within \u00b15% of true effect", {
    skip_if_not(
        Sys.getenv("MLPSCORE_RUN_ACCEPTANCE") == "true",
        "Skipping slow acceptance test"
    )
    # For full run, disable test mode temporarily to run full number of trees
    options(MLPScore.test_mode = FALSE)
    on.exit(options(MLPScore.test_mode = TRUE), add = TRUE)

    set.seed(2026)
    p <- list(
        num_patients = 1000,
        num_visits = 5,
        n_cohorts = 3,
        rho_uv = 0.4,
        adherence_intercept = 0,
        outcome_type = "continuous",
        adherence_type = "binomial",
        compliance_threshold = 0.8,
        trt2_outcome_effect = 0.5,
        trt3_outcome_effect = 1.0
    )

    results <- run_replicated_scenario(
        p,
        n_reps = 200,
        level = "pt",
        seed_base = 1
    )
    perf <- compute_performance_metrics(
        results,
        true_effects = get_true_effects(p),
        df = 199
    )

    ps_glm_t2 <- perf[perf$Method == "PS_glm" & perf$Term == "Treatment_2", ]
    relative_bias <- abs(ps_glm_t2$Bias) / abs(ps_glm_t2$True_Effect)

    expect_true(
        relative_bias <= 0.05,
        info = paste(
            "PS_glm relative bias for Treatment_2:",
            round(relative_bias, 4),
            "(should be <= 0.05)"
        )
    )
})

test_that("acceptance: PS_glm 95% CI coverage between 0.93 and 0.97", {
    skip_if_not(
        Sys.getenv("MLPSCORE_RUN_ACCEPTANCE") == "true",
        "Skipping slow acceptance test"
    )
    # For full run, disable test mode temporarily to run full number of trees
    options(MLPScore.test_mode = FALSE)
    on.exit(options(MLPScore.test_mode = TRUE), add = TRUE)

    set.seed(2026)
    p <- list(
        num_patients = 1000,
        num_visits = 5,
        n_cohorts = 3,
        rho_uv = 0.4,
        adherence_intercept = 0,
        outcome_type = "continuous",
        adherence_type = "binomial",
        compliance_threshold = 0.8,
        trt2_outcome_effect = 0.5,
        trt3_outcome_effect = 1.0
    )

    results <- run_replicated_scenario(
        p,
        n_reps = 200,
        level = "pt",
        seed_base = 1
    )
    perf <- compute_performance_metrics(
        results,
        true_effects = get_true_effects(p),
        df = 199
    )

    ps_glm_t2 <- perf[perf$Method == "PS_glm" & perf$Term == "Treatment_2", ]

    expect_gte(
        ps_glm_t2$Coverage,
        0.93,
        info = paste(
            "PS_glm coverage:",
            round(ps_glm_t2$Coverage, 4),
            "(should be >= 0.93)"
        )
    )
    expect_lte(
        ps_glm_t2$Coverage,
        0.97,
        info = paste(
            "PS_glm coverage:",
            round(ps_glm_t2$Coverage, 4),
            "(should be <= 0.97)"
        )
    )
})

test_that("acceptance: ESS >= 50% of original N for all PS methods", {
    skip_if_not(
        Sys.getenv("MLPSCORE_RUN_ACCEPTANCE") == "true",
        "Skipping slow acceptance test"
    )
    # For full run, disable test mode temporarily to run full number of trees
    options(MLPScore.test_mode = FALSE)
    on.exit(options(MLPScore.test_mode = TRUE), add = TRUE)

    set.seed(2026)
    p <- list(
        num_patients = 1000,
        num_visits = 5,
        n_cohorts = 3,
        rho_uv = 0.4,
        adherence_intercept = 0,
        outcome_type = "continuous",
        adherence_type = "binomial",
        compliance_threshold = 0.8
    )
    dat <- run_simulation(p, seed = 2026)
    weighted <- estimate_ps_and_weights(dat, level = "pt", seed = 42)
    diag <- calculate_ps_diagnostics(weighted)

    ess_ratio <- diag$ESS$ESS / diag$ESS$Original_N
    expect_true(
        all(ess_ratio >= 0.5),
        info = paste(
            "ESS ratios:",
            paste(round(ess_ratio, 3), collapse = ", "),
            "(all should be >= 0.5)"
        )
    )
})

test_that("acceptance: SMD < 0.1 for all covariates after PS_glm weighting", {
    skip_if_not(
        Sys.getenv("MLPSCORE_RUN_ACCEPTANCE") == "true",
        "Skipping slow acceptance test"
    )
    # For full run, disable test mode temporarily to run full number of trees
    options(MLPScore.test_mode = FALSE)
    on.exit(options(MLPScore.test_mode = TRUE), add = TRUE)

    set.seed(2026)
    p <- list(
        num_patients = 1000,
        num_visits = 5,
        n_cohorts = 3,
        rho_uv = 0.4,
        adherence_intercept = 0,
        outcome_type = "continuous",
        adherence_type = "binomial",
        compliance_threshold = 0.8
    )
    dat <- run_simulation(p, seed = 2026)
    weighted <- estimate_ps_and_weights(dat, level = "pt", seed = 42)
    diag <- calculate_ps_diagnostics(weighted)

    smd_after <- diag$SMD$w_glm
    expect_true(
        all(abs(smd_after) < 0.1, na.rm = TRUE),
        info = paste(
            "SMD after PS_glm weighting:",
            paste(round(smd_after, 3), collapse = ", "),
            "(all |SMD| should be < 0.1)"
        )
    )
})

test_that("acceptance: no NA estimates in any method under default scenario", {
    skip_if_not(
        Sys.getenv("MLPSCORE_RUN_ACCEPTANCE") == "true",
        "Skipping slow acceptance test"
    )
    # For full run, disable test mode temporarily to run full number of trees
    options(MLPScore.test_mode = FALSE)
    on.exit(options(MLPScore.test_mode = TRUE), add = TRUE)

    set.seed(2026)
    p <- list(
        num_patients = 1000,
        num_visits = 5,
        n_cohorts = 3,
        rho_uv = 0.4,
        adherence_intercept = 0,
        outcome_type = "continuous",
        adherence_type = "binomial",
        compliance_threshold = 0.8,
        trt2_outcome_effect = 0.5,
        trt3_outcome_effect = 1.0
    )
    dat <- run_simulation(p, seed = 2026)
    weighted <- estimate_ps_and_weights(dat, level = "pt", seed = 42)
    pops <- get_comparison_populations(weighted)
    summary_df <- summarize_comparisons(weighted, pops, level = "pt")

    expect_false(
        any(is.na(summary_df$Estimate)),
        info = paste(
            "NA estimates found in methods:",
            paste(
                unique(summary_df$Method[is.na(summary_df$Estimate)]),
                collapse = ", "
            )
        )
    )
    expect_false(
        any(is.na(summary_df$StdError)),
        info = paste(
            "NA StdErrors found in methods:",
            paste(
                unique(summary_df$Method[is.na(summary_df$StdError)]),
                collapse = ", "
            )
        )
    )
})
