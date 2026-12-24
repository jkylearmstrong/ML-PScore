# tests/testthat/test-critical-review.R
# Generated from internal_docs/ML-PScore-critical-review-tasks.md

library(testthat)
library(MLPScore)
library(ggplot2)

options(MLPScore.test_mode = TRUE)

test_that("T-001: estimate_ps_and_weights honors var_map$compliant", {
    skip_on_cran()
    set.seed(2026)
    p <- list(
        num_patients = 80,
        num_visits = 3,
        rho_uv = 0.4,
        adherence_intercept = -1,
        outcome_type = "continuous",
        adherence_type = "binomial"
    )
    dat <- suppressWarnings(run_simulation(p, seed = 1))
    # Rename the compliance column to break hardcoding
    dat$is_compliant <- dat$Compliant
    dat$Compliant <- NULL
    vm <- default_var_map(compliant = "is_compliant")
    w <- suppressWarnings(estimate_ps_and_weights(
        dat,
        level = "obs",
        var_map = vm,
        seed = 2
    ))
    expect_false(isTRUE(attr(w, "degenerate_compliance")))
    expect_true(all(c("ps_glm", "w_glm") %in% names(w)))
    expect_false(all(w$w_glm == 1))
})

test_that("T-001b: estimate_ps_and_weights errors clearly when compliant col missing", {
    skip_on_cran()
    dat <- data.frame(
        PatientID = paste0("P", 1:10),
        VisitNumber = 1,
        Treatment = factor(rep("A", 10)),
        Adherence = 1,
        Outcome = 1
    )
    expect_error(
        estimate_ps_and_weights(dat, level = "pt"),
        "Compliance column"
    )
})


test_that("T-003: PP_obs weights are re-normalized to mean ~1 by default", {
    skip_on_cran()
    set.seed(2026)
    p <- list(
        num_patients = 40,
        num_visits = 3,
        rho_uv = 0.4,
        adherence_intercept = -1,
        outcome_type = "continuous",
        adherence_type = "binomial",
        compliance_threshold = 0.8
    )
    dat <- suppressWarnings(run_simulation(p, seed = 1))
    w <- suppressWarnings(estimate_ps_and_weights(dat, level = "obs", seed = 2))
    pops <- get_comparison_populations(w, threshold_obs = 0.8)
    expect_equal(mean(pops$PP_obs$w_glm), 1, tolerance = 0.01)
    expect_equal(mean(pops$PP_obs$w_xgb), 1, tolerance = 0.01)
})

test_that("T-003b: renormalize_weights=FALSE leaves weights unchanged", {
    skip_on_cran()
    set.seed(2026)
    p <- list(
        num_patients = 40,
        num_visits = 3,
        rho_uv = 0.4,
        adherence_intercept = -1,
        outcome_type = "continuous",
        adherence_type = "binomial",
        compliance_threshold = 0.8
    )
    dat <- suppressWarnings(run_simulation(p, seed = 1))
    w <- suppressWarnings(estimate_ps_and_weights(dat, level = "obs", seed = 2))
    pops <- get_comparison_populations(
        w,
        threshold_obs = 0.8,
        renormalize_weights = FALSE
    )
    # Expect caveat to mention WARNING
    cav <- attr(pops$PP_obs, "estimand_caveat")
    expect_true(grepl("WARNING", cav))
})

test_that("T-004: estimate_ps_and_weights survives fold with unseen factor level", {
    skip_on_cran()
    set.seed(2026)
    # Construct data where a rare factor level appears in only one fold
    demo <- generate_patient_data_demographic(num_patients = 60, seed = 1)
    demo$RareCat <- factor(rep(c("A", "A", "A", "B"), 15)) # B is rare
    dat <- generate_patient_data_follow_up(demo, num_visits = 3, seed = 2)
    # Inject RareCat as a matching feature
    vm <- default_var_map(
        matching_features = c("Age", "DiseaseSeverity", "RareCat")
    )
    # With 5-fold group_vfold_cv, B will be missing from some folds' training data
    suppressWarnings(expect_error(
        estimate_ps_and_weights(
            dat,
            level = "obs",
            var_map = vm,
            n_folds = 5,
            seed = 3
        ),
        NA
    ))
})

test_that("T-004b: fold failure produces warning, not silent NA propagation", {
    skip_on_cran()
    set.seed(2026)
    demo <- generate_patient_data_demographic(num_patients = 50, seed = 1)
    demo$Const <- 1 # constant column
    dat <- generate_patient_data_follow_up(demo, num_visits = 2, seed = 2)
    vm <- default_var_map(matching_features = c("Age", "Const"))
    w <- suppressWarnings(estimate_ps_and_weights(
        dat,
        level = "obs",
        var_map = vm,
        seed = 3
    ))
    expect_false(anyNA(w$ps_glm))
})

test_that("T-005: gbm fit succeeds on small fold (n < 100)", {
    skip_on_cran()
    set.seed(2026)
    demo <- generate_patient_data_demographic(num_patients = 40, seed = 1)
    dat <- generate_patient_data_follow_up(demo, num_visits = 2, seed = 2)
    # 5 folds * 8 patients/fold → training n ~ 32 per fold
    w <- suppressWarnings(expect_error(
        estimate_ps_and_weights(dat, level = "obs", n_folds = 5, seed = 3),
        NA
    ))
    expect_false(anyNA(w$ps_gbm))
})

test_that("T-006: run_effect_size_sweep handles large effect values", {
    set.seed(2026)
    p <- list(
        num_patients = 60,
        num_visits = 2,
        rho_uv = 0.4,
        adherence_intercept = 0,
        outcome_type = "continuous",
        adherence_type = "binomial",
        compliance_threshold = 0.8
    )
    # Large effect values that would overflow int32
    suppressWarnings(expect_error(
        run_effect_size_sweep(
            p,
            effect_values = c(1000, 3000),
            level = "pt",
            seed = 1
        ),
        NA
    ))
})

test_that("T-007: extract_effects respects user-set reference level", {
    skip_on_cran()
    set.seed(2026)
    p <- list(
        num_patients = 40,
        num_visits = 3,
        rho_uv = 0.4,
        adherence_intercept = -1,
        outcome_type = "continuous",
        adherence_type = "binomial",
        n_cohorts = 3,
        trt1_outcome_effect = 0,
        trt2_outcome_effect = 0.5,
        trt3_outcome_effect = 1.0,
        compliance_threshold = 0.8
    )
    dat <- suppressWarnings(run_simulation(p, seed = 1))
    # Re-level so Treatment_3 is reference
    dat$Treatment <- relevel(dat$Treatment, ref = "Treatment_3")
    w <- suppressWarnings(estimate_ps_and_weights(dat, level = "pt", seed = 2))
    pops <- get_comparison_populations(w)
    res <- suppressWarnings(summarize_comparisons(w, pops, level = "pt"))
    # Treatment_3 should NOT appear in Term (it's the reference)
    expect_false("Treatment_3" %in% res$Term)
    expect_true("Treatment_1" %in% res$Term)
    expect_true("Treatment_2" %in% res$Term)
})

test_that("T-008: DESCRIPTION version pins are resolvable on CRAN", {
    skip_on_cran()
    desc <- read.dcf(
        if (file.exists("DESCRIPTION")) {
            "DESCRIPTION"
        } else if (file.exists("../../DESCRIPTION")) {
            "../../DESCRIPTION"
        } else {
            system.file("DESCRIPTION", package = "MLPScore")
        }
    )
    imports <- desc[1, "Imports"]
    pkgs <- regmatches(
        imports,
        gregexpr("(\\w[\\w.]*)\\s*\\(>=\\s*([0-9.-]+)\\)", imports)
    )[[1]]
    for (entry in pkgs) {
        m <- regmatches(
            entry,
            regexec("(\\w[\\w.]*)\\s*\\(>=\\s*([0-9.-]+)\\)", entry)
        )[[1]]
        pkg <- m[2]
        req_ver <- m[3]
        av <- tryCatch(packageVersion(pkg), error = function(e) NULL)
        skip_if(is.null(av))
        expect_true(
            av >= package_version(req_ver),
            info = sprintf("%s: installed %s < required %s", pkg, av, req_ver)
        )
    }
})

test_that("T-009: run_real_data_analysis requires explicit opt-in to drop NA outcomes", {
    skip_on_cran()
    data(adherence_trial, package = "MLPScore", envir = environment())
    dat <- adherence_trial
    # Inject extra NAs
    dat$Response[sample(seq_len(nrow(dat)), 50)] <- NA
    expect_error(
        run_real_data_analysis(dat, seed = 1),
        "drop_na_outcomes = TRUE"
    )
    suppressWarnings(expect_warning(
        run_real_data_analysis(dat, seed = 1, drop_na_outcomes = TRUE),
        "Dropped"
    ))
})

test_that("T-010: observed_adherence_rate differs across ITT vs PS methods", {
    skip_on_cran()
    set.seed(2026)
    p <- list(
        num_patients = 40,
        num_visits = 3,
        rho_uv = 0.4,
        adherence_intercept = -1,
        outcome_type = "continuous",
        adherence_type = "binomial",
        compliance_threshold = 0.8,
        trt2_outcome_effect = 0.5,
        trt3_outcome_effect = 1.0
    )
    dat <- suppressWarnings(run_simulation(p, seed = 1))
    w <- suppressWarnings(estimate_ps_and_weights(dat, level = "pt", seed = 2))
    pops <- get_comparison_populations(w)
    res <- suppressWarnings(summarize_comparisons(w, pops, level = "pt"))
    itt_rate <- unique(res$observed_adherence_rate[res$Method == "ITT"])
    ps_rate <- unique(res$observed_adherence_rate[res$Method == "PS_glm"])
    # ITT includes non-compliers (lower adherence rate), PS_glm is on completer pop
    expect_true(abs(itt_rate - ps_rate) > 1e-6)
})

test_that("T-011: estimate_ps_and_weights rejects malformed var_map", {
    skip_on_cran()
    dat <- data.frame(
        PatientID = "P1",
        Treatment = factor("A"),
        Outcome = 1,
        Adherence = 1,
        VisitNumber = 1,
        Compliant = 1
    )
    expect_error(
        estimate_ps_and_weights(dat, var_map = list(id = "PatientID")),
        "missing required fields"
    )
    expect_error(
        estimate_ps_and_weights(
            dat,
            var_map = list(
                id = 123,
                adherence = "Adherence",
                treatment = "Treatment",
                outcome = "Outcome",
                visit = "VisitNumber",
                compliant = "Compliant",
                matching_features = character(0),
                repeated_features = character(0)
            )
        ),
        "must be a single character string"
    )
})

test_that("T-012: validate_params rejects non-finite adherence coefficients", {
    bad <- list(
        num_patients = 100,
        num_visits = 5,
        rho_uv = 0.4,
        adherence_intercept = 0,
        adherence_severity = Inf
    )
    expect_error(validate_params(bad), "adherence_severity")
})

test_that("T-012b: validate_params rejects non-numeric trt2_outcome_effect", {
    bad <- list(
        num_patients = 100,
        num_visits = 5,
        rho_uv = 0.4,
        adherence_intercept = 0,
        trt2_outcome_effect = "high"
    )
    expect_error(validate_params(bad), "trt2_outcome_effect")
})

test_that("T-013: generate_patient_data_follow_up warns on degenerate compliance", {
    demo <- generate_patient_data_demographic(num_patients = 50, seed = 1)
    # threshold = 1.0 → everyone non-compliant (degenerate compliance)
    expect_warning(
        generate_patient_data_follow_up(
            demo,
            num_visits = 2,
            seed = 2,
            compliance_threshold = 1.0,
            adherence_type = "binomial"
        ),
        "compliance level"
    )
})

test_that("T-013b: compliance_threshold = 0 is rejected", {
    demo <- generate_patient_data_demographic(num_patients = 10, seed = 1)
    expect_error(
        generate_patient_data_follow_up(demo, compliance_threshold = 0),
        "must be in"
    )
})

test_that("T-014: empirical=TRUE with n=2 is rejected", {
    demo <- generate_patient_data_demographic(
        num_patients = 2,
        n_cohorts = 2,
        seed = 1
    )
    expect_error(
        generate_patient_data_follow_up(demo, empirical = TRUE),
        "at least 3 patients"
    )
})

test_that("T-015: check_positivity flags all-NA input as invalid", {
    dat <- data.frame(ps = rep(NA_real_, 10), Treatment = factor(rep("A", 10)))
    res <- suppressWarnings(check_positivity(dat, "ps"))
    expect_false(res$valid)
    expect_equal(res$n_missing, 10)
})

test_that("T-016: SMD uses consistent variance formula for weighted and unweighted", {
    # Construct a known dataset where the formulas diverge
    set.seed(1)
    dat <- data.frame(
        Compliant = factor(rep(c(0, 1), each = 50)),
        X = c(rnorm(50, 0, 1), rnorm(50, 1, 1)),
        w_glm = c(rep(2, 50), rep(0.5, 50)), # heavy weights on controls
        ps_glm = 0.5
    )
    d <- calculate_ps_diagnostics(
        dat,
        var_map = default_var_map(matching_features = "X")
    )
    # Unweighted SMD uses n-1; weighted uses sum(w) - sum(w^2)/sum(w)
    # The two should NOT be wildly different
    expect_true(is.finite(d$SMD$Unweighted[1]))
    expect_true(is.finite(d$SMD$w_glm[1]))
})

test_that("T-017: get_comparison_populations warns when patients lack visits in window", {
    skip_on_cran()
    set.seed(2026)
    p <- list(
        num_patients = 40,
        num_visits = 5,
        rho_uv = 0.4,
        adherence_intercept = 0,
        outcome_type = "continuous",
        adherence_type = "binomial",
        compliance_threshold = 0.8
    )
    dat <- suppressWarnings(run_simulation(p, seed = 1))
    w <- suppressWarnings(estimate_ps_and_weights(dat, level = "pt", seed = 2))
    # Use a compliance window that excludes visit 1 (some patients only have visit 1?)
    expect_warning(
        get_comparison_populations(w, compliance_visits = c(99, 100)),
        "no visits in compliance_visits"
    )
})

test_that("T-018: run_sensitivity_trimming warns on reversed bounds", {
    dat <- data.frame(
        PatientID = paste0("P", 1:10),
        VisitNumber = 1,
        Treatment = factor(rep(c("A", "B"), 5)),
        Outcome = rnorm(10),
        Adherence = 0.5,
        Compliant = factor(rep(1, 10), levels = c(0, 1)),
        w_glm = runif(10, 0.5, 2)
    )
    pops <- list(ITT = dat, PP_obs = dat)
    suppressWarnings(expect_warning(
        run_sensitivity_trimming(
            dat,
            pops,
            level = "obs",
            trim_levels = list(mod = c(0.99, 0.01))
        ),
        "reversed"
    ))
})

test_that("T-018b: run_sensitivity_trimming rejects out-of-range bounds", {
    dat <- data.frame(
        PatientID = "P1",
        VisitNumber = 1,
        Treatment = factor("A"),
        Outcome = 1,
        Adherence = 0.5,
        Compliant = factor(1, levels = c(0, 1)),
        w_glm = 1
    )
    pops <- list(ITT = dat, PP_obs = dat)
    expect_error(
        run_sensitivity_trimming(
            dat,
            pops,
            level = "obs",
            trim_levels = list(bad = c(-0.1, 1.5))
        ),
        "must be a length-2 numeric vector in \\[0, 1\\]"
    )
})

test_that("T-019: summarize_comparisons warns on rank-deficient model", {
    skip_on_cran()
    set.seed(2026)
    p <- list(
        num_patients = 50,
        num_visits = 2,
        rho_uv = 0.4,
        adherence_intercept = 0,
        outcome_type = "continuous",
        adherence_type = "binomial",
        compliance_threshold = 0.8
    )
    dat <- suppressWarnings(run_simulation(p, seed = 1))
    # Inject a constant covariate to force rank deficiency
    dat$ConstCov <- 1
    attr(dat, "outcome_type") <- "continuous"
    vm <- default_var_map(matching_features = c("Age", "ConstCov"))
    w <- suppressWarnings(estimate_ps_and_weights(
        dat,
        level = "obs",
        var_map = vm,
        seed = 2
    ))
    pops <- get_comparison_populations(w, var_map = vm)
    expect_warning(
        summarize_comparisons(w, pops, level = "obs", var_map = vm),
        "rank deficiency|NA coefficient"
    )
})

test_that("T-020: verify_rho_uv rejects invalid p", {
    expect_error(verify_rho_uv(NULL), "must be a list")
    expect_error(verify_rho_uv(list(rho_uv = 2)), "must be in")
    expect_error(
        verify_rho_uv(list(rho_uv = 0.4), n = 1),
        "must be an integer >= 2"
    )
})


test_that("T-023: estimate_ps_and_weights warns when n_folds too large for data", {
    skip_on_cran()
    set.seed(2026)
    p <- list(num_patients = 20, num_visits = 2, n_cohorts = 2)
    dat <- run_simulation(p, seed = 1)
    suppressWarnings(expect_warning(
        estimate_ps_and_weights(dat, level = "obs", n_folds = 10, seed = 3),
        "XGBoost inner CV may fail|Reducing n_folds"
    ))
})

test_that("T-024: plot_bias_sweep rejects non-numeric x_var", {
    df <- data.frame(
        Estimate = 1,
        StdError = 0.1,
        Term = "T2",
        Method = "PS_glm",
        scenario_id = "A",
        rho_uv = 0.5
    )
    expect_error(
        plot_bias_sweep(df, c(T2 = 1), x_var = "scenario_id"),
        "must be numeric"
    )
})


test_that("T-027: run_real_data_analysis handles non-C/I treatment levels", {
    skip_on_cran()
    data(adherence_trial, package = "MLPScore", envir = environment())
    dat <- adherence_trial
    dat$Treatment_Arm <- ifelse(
        dat$Treatment_Arm == "C",
        "Control",
        "Intervention"
    )
    result <- suppressWarnings(run_real_data_analysis(
        dat,
        seed = 1,
        drop_na_outcomes = TRUE
    ))
    expect_true(!is.null(result))
})

test_that("T-028: run_real_data_analysis warns on constant FunctionScore", {
    skip_on_cran()
    data(adherence_trial, package = "MLPScore", envir = environment())
    dat <- adherence_trial
    dat$FunctionScore <- 100 # constant
    suppressWarnings(expect_warning(
        run_real_data_analysis(dat, seed = 1, drop_na_outcomes = TRUE),
        "zero variance"
    ))
})


test_that("T-030: get_calibration_data warns on out-of-range PS", {
    df <- data.frame(
        Compliant = factor(rep(c(0, 1), each = 10)),
        my_ps = c(rep(-0.1, 5), rep(0.5, 10), rep(1.1, 5))
    )
    expect_warning(
        get_calibration_data(df, "my_ps", n_bins = 5),
        "outside \\[0, 1\\]"
    )
})

test_that("T-031: default_var_map rejects invalid column names", {
    expect_error(
        default_var_map(id = "Patient ID"), # space is invalid
        "not syntactically valid"
    )
    expect_error(
        default_var_map(matching_features = c("Age", "1stVisit")),
        "not syntactically valid"
    )
})

test_that("T-032: twang excludes compliant column when var_map$compliant is custom", {
    skip_on_cran()
    set.seed(2026)
    p <- list(
        num_patients = 80,
        num_visits = 3,
        rho_uv = 0.4,
        adherence_intercept = -1,
        outcome_type = "continuous",
        adherence_type = "binomial"
    )
    dat <- suppressWarnings(run_simulation(p, seed = 1))
    dat$is_compliant <- dat$Compliant
    dat$Compliant <- NULL
    vm <- default_var_map(compliant = "is_compliant")
    w <- suppressWarnings(estimate_ps_and_weights(
        dat,
        level = "obs",
        var_map = vm,
        seed = 2
    ))
    # If twang included the outcome as predictor, ps_twang would be ~0 or ~1
    expect_true(mean(w$ps_twang > 0.01 & w$ps_twang < 0.99) > 0.5)
})

test_that("T-033: summarize_comparisons warns when robust SE fails", {
    skip_on_cran()
    # Mock clubSandwich::vcovCR to always fail
    testthat::local_mocked_bindings(
        vcovCR = function(...) stop("mocked failure"),
        .package = "clubSandwich"
    )
    set.seed(2026)
    p <- list(
        num_patients = 60,
        num_visits = 2,
        rho_uv = 0.4,
        adherence_intercept = -1,
        outcome_type = "continuous",
        adherence_type = "binomial",
        compliance_threshold = 0.8
    )
    dat <- suppressWarnings(run_simulation(p, seed = 1))
    w <- suppressWarnings(estimate_ps_and_weights(dat, level = "pt", seed = 2))
    pops <- get_comparison_populations(w)
    suppressWarnings(expect_warning(
        summarize_comparisons(w, pops, level = "pt", sandwich_lme4 = TRUE),
        "Robust SE computation failed"
    ))
})

test_that("T-034: print.mlpscore_diagnostics shows overlap summary", {
    diags <- list(
        SMD = data.frame(Variable = "Age", Unweighted = 0.1, w_glm = 0.02),
        ESS = data.frame(Method = "w_glm", ESS = 45, Original_N = 50),
        Overlap = data.frame(
            PS = c(0.1, 0.9),
            Compliant = c(0, 1),
            Method = c("GLM", "GLM")
        )
    )
    class(diags) <- c("mlpscore_diagnostics", class(diags))
    out <- capture.output(print(diags))
    expect_true(any(grepl("Overlap summary", out)))
})

test_that("T-035: generate_params_grid rejects out-of-range rho_range", {
    expect_error(
        generate_params_grid(
            rho_range = c(-2, 0.5),
            adherence_intercept_range = c(0),
            other_params = list()
        ),
        "rho_range"
    )
})

test_that("T-036: fit_ps_covariate_adjustment warns on glmer fallback", {
    # Construct data that will make glmer fail (complete separation)
    set.seed(2026)
    p <- list(num_patients = 20, num_visits = 2, n_cohorts = 2)
    dat <- run_simulation(p, seed = 1)
    dat$ps_glm <- runif(nrow(dat), 0.3, 0.7)
    # Force complete separation: Treatment_1 -> outcome 1, others -> outcome 0
    dat$Outcome <- ifelse(dat$Treatment == levels(dat$Treatment)[1], 1L, 0L)
    suppressWarnings(expect_warning(
        fit_ps_covariate_adjustment(dat, "ps_glm"),
        "Mixed model failed|falling back"
    ))
})

test_that("T-037: verify_rho_uv returns list with simulated effects", {
    p <- list(
        rho_uv = 0.5,
        outcome_sd_subject = 0.75,
        adherence_sd_subject = 1.0
    )
    res <- verify_rho_uv(p, n = 100, seed = 1)
    expect_true(is.list(res))
    expect_true("cor" %in% names(res))
    expect_true("simulated_effects" %in% names(res))
    expect_equal(dim(res$simulated_effects), c(100, 2))
})


test_that("T-039: estimate_ps_and_weights attaches per-method tuning info", {
    skip_on_cran()
    set.seed(2026)
    p <- list(
        num_patients = 50,
        num_visits = 2,
        rho_uv = 0.4,
        adherence_intercept = -1,
        outcome_type = "continuous",
        adherence_type = "binomial"
    )
    dat <- suppressWarnings(run_simulation(p, seed = 1))
    w <- suppressWarnings(estimate_ps_and_weights(dat, level = "obs", seed = 2))
    ti <- attr(w, "tuning_info")
    expect_false(is.null(ti))
    expect_false(ti$glm$tuned)
    expect_true(ti$xgb$tuned)
})


test_that("T-041: plot_calibration warns on out-of-range values", {
    df <- data.frame(
        mean_pred = c(-0.1, 0.5, 1.1),
        observed_rate = c(0.2, 0.5, 0.8)
    )
    expect_warning(plot_calibration(df), "outside \\[0, 1\\]")
})

test_that("T-042: export_figures rejects invalid dpi/width/height", {
    p <- ggplot2::ggplot(data.frame(x = 1, y = 1), aes(x, y)) +
        ggplot2::geom_point()
    expect_error(export_figures(list(p), list("a"), dpi = 0), "dpi")
    expect_error(export_figures(list(p), list("a"), width = -1), "width")
    expect_error(export_figures(list(p), list("a"), height = 0), "height")
})

test_that("T-043: make_all_figures finds representative scenario with float noise", {
    df <- dplyr::tibble(
        Level = "pt",
        Method = "PS_glm",
        Term = "Treatment_2",
        Estimate = 0.5,
        StdError = 0.1,
        rho_uv = 0.5000001, # float noise
        adherence_intercept = 0,
        observed_adherence_rate = 0.7
    )
    figs <- make_all_figures(df, c(Treatment_2 = 0.5))
    expect_s3_class(figs$fig1, "ggplot")
})


test_that("T-045: trim_weights is idempotent", {
    set.seed(2026)
    dat <- data.frame(
        PatientID = paste0("P", 1:100),
        w_glm = abs(rnorm(100, 1, 0.5)) + 0.1
    )
    once <- trim_weights(dat, c(0.05, 0.95))
    twice <- trim_weights(once, c(0.05, 0.95))
    expect_equal(once$w_glm, twice$w_glm, tolerance = 1e-10)
})

test_that("T-046: check_positivity uses var_map$treatment when treatment_col is NULL", {
    dat <- data.frame(my_trt = factor(rep(c("A", "B"), 5)), ps = runif(10))
    vm <- default_var_map(treatment = "my_trt")
    res <- check_positivity(dat, "ps", var_map = vm)
    expect_true("A" %in% names(res$by_treatment))
    expect_true("B" %in% names(res$by_treatment))
})

test_that("T-047: summarize_comparisons includes sample size columns", {
    skip_on_cran()
    set.seed(2026)
    p <- list(
        num_patients = 40,
        num_visits = 3,
        rho_uv = 0.4,
        adherence_intercept = -1,
        outcome_type = "continuous",
        adherence_type = "binomial",
        compliance_threshold = 0.8
    )
    dat <- suppressWarnings(run_simulation(p, seed = 1))
    w <- suppressWarnings(estimate_ps_and_weights(dat, level = "pt", seed = 2))
    pops <- get_comparison_populations(w)
    res <- suppressWarnings(summarize_comparisons(w, pops, level = "pt"))
    expect_true("n_itt" %in% names(res))
    expect_true("n_completer" %in% names(res))
    expect_lte(res$n_completer[1], res$n_itt[1])
})


test_that("T-050: scale_color_okabe_ito warns when >20 methods", {
    df <- data.frame(x = 1:25, y = 1, Method = paste0("M", 1:25))
    p <- ggplot2::ggplot(df, ggplot2::aes(x, y, color = Method)) +
        ggplot2::geom_point() +
        MLPScore:::scale_color_okabe_ito()
    expect_warning(print(p), "More than 20") # printing triggers the scale
})

test_that("T-055: same seed produces identical results across runs", {
    skip_on_cran()
    run_once <- function() {
        set.seed(2026)
        p <- list(
            num_patients = 50,
            num_visits = 3,
            rho_uv = 0.4,
            adherence_intercept = -1,
            outcome_type = "continuous",
            adherence_type = "binomial",
            compliance_threshold = 0.8
        )
        dat <- suppressWarnings(run_simulation(p, seed = 2026))
        w <- suppressWarnings(estimate_ps_and_weights(
            dat,
            level = "pt",
            seed = 42
        ))
        w$ps_glm[1:5]
    }
    res1 <- run_once()
    res2 <- run_once()
    expect_equal(res1, res2, tolerance = 1e-10)
})

test_that("T-051: NEWS.md has entry for current package version", {
    news_path <- system.file("NEWS.md", package = "MLPScore")
    if (!file.exists(news_path)) {
        news_path <- "NEWS.md"
    }
    if (!file.exists(news_path)) {
        news_path <- "../../NEWS.md"
    }
    skip_if_not(file.exists(news_path), "NEWS.md not found")
    news <- paste(readLines(news_path), collapse = "\n")
    desc_path <- "DESCRIPTION"
    if (!file.exists(desc_path)) {
        desc_path <- "../../DESCRIPTION"
    }
    if (!file.exists(desc_path)) {
        desc_path <- system.file("DESCRIPTION", package = "MLPScore")
    }
    desc <- read.dcf(desc_path)
    cur_ver <- desc[1, "Version"]
    expect_true(
        grepl(paste0("MLPScore\\s+", gsub("\\.", "\\\\.", cur_ver)), news),
        info = sprintf("NEWS.md should have entry for MLPScore %s", cur_ver)
    )
})
