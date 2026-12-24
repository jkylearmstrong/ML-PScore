# The scores, the populations, and the diagnostics must describe the same event.

vm <- default_var_map(
    matching_features = c("X1", "X2"),
    repeated_features = character(0)
)
ctl <- ps_control(n_folds = 2, test_mode = TRUE)

# Two-arm data in which treatment depends on X1. `levels` sets the factor order.
make_trial <- function(n = 200, levels = c("A", "B"), effect = 1, seed = 1) {
    withr::with_seed(seed, {
        x1 <- rnorm(n)
        x2 <- rnorm(n)
        treated <- rbinom(n, 1, plogis(1.2 * x1))
        dat <- data.frame(
            PatientID = rep(sprintf("P%04d", seq_len(n)), each = 3),
            VisitNumber = rep(1:3, n),
            Treatment = factor(
                rep(levels[treated + 1], each = 3),
                levels = levels
            ),
            X1 = rep(x1, each = 3),
            X2 = rep(x2, each = 3),
            Adherence = runif(3 * n, 0.55, 1)
        )
        dat$Compliant <- factor(
            as.integer(dat$Adherence >= 0.8),
            levels = c(0, 1)
        )
        dat$Outcome <- effect *
            rep(treated, each = 3) +
            2 * dat$X1^2 +
            dat$X1 +
            rep(rnorm(n, sd = 0.5), each = 3) +
            rnorm(3 * n, sd = 0.5)
        dat
    })
}

quiet_weights <- function(...) {
    suppressWarnings(estimate_ps_and_weights(
        ...,
        var_map = vm,
        control = ctl,
        seed = 1
    ))
}

test_that("AIPW refuses adherence scores", {
    w <- quiet_weights(make_trial(60), level = "obs")
    pops <- get_comparison_populations(w, var_map = vm)

    expect_error(
        fit_aipw(w, "ps_glm", var_map = vm),
        class = "mlpscore_error_aipw_ps_target"
    )
    expect_error(
        summarize_comparisons(
            w,
            pops,
            level = "obs",
            var_map = vm,
            estimate_aipw = TRUE
        ),
        class = "mlpscore_error_aipw_ps_target"
    )
    expect_error(
        run_per_protocol_analysis(
            make_trial(60),
            var_map = vm,
            estimate_aipw = TRUE
        ),
        class = "mlpscore_error_aipw_ps_target"
    )
})

test_that("treatment scores model the second factor level, whatever its name", {
    for (lev in list(c("A", "B"), c("Placebo", "Drug"))) {
        dat <- make_trial(400, levels = lev)
        for (level in c("pt", "obs")) {
            w <- quiet_weights(dat, level = level, ps_target = "treatment")
            is_second <- w$Treatment == lev[2]
            expect_gt(mean(w$ps_glm[is_second]), mean(w$ps_glm[!is_second]))
        }
    }
})

test_that("AIPW does not depend on the names of the arms", {
    est <- vapply(
        list(c("A", "B"), c("Placebo", "Drug")),
        function(lev) {
            w <- quiet_weights(
                make_trial(400, levels = lev),
                level = "obs",
                ps_target = "treatment"
            )
            fit_aipw(w, "ps_glm", var_map = vm)$estimate
        },
        numeric(1)
    )
    expect_equal(est[1], est[2])
})

test_that("AIPW rows are labelled as the intent-to-treat cohort", {
    w <- quiet_weights(make_trial(60), level = "obs", ps_target = "treatment")
    pops <- get_comparison_populations(w, var_map = vm)
    res <- suppressWarnings(summarize_comparisons(
        w,
        pops,
        level = "obs",
        var_map = vm,
        estimate_aipw = TRUE
    ))
    expect_setequal(
        res$Population[startsWith(res$Method, "AIPW_")],
        "Intent-to-treat cohort"
    )
})

test_that("patient-level weights and PP_pt agree on who is adherent", {
    dat <- make_trial(100)
    # Adherent after baseline, but not when the first visit is averaged in
    dat$Adherence[dat$PatientID == "P0001"] <- c(0, 0.9, 0.9)
    # Not adherent after baseline, but adherent when the first visit counts
    dat$Adherence[dat$PatientID == "P0002"] <- c(1, 0.75, 0.75)
    # Exactly at the threshold
    dat$Adherence[dat$PatientID == "P0003"] <- c(0, 0.8, 0.8)
    # No adherence data after baseline
    dat$Adherence[dat$PatientID == "P0004"] <- c(1, NA, NA)

    w <- quiet_weights(dat, level = "pt")
    pops <- suppressWarnings(get_comparison_populations(w, var_map = vm))
    adherent <- unique(w$PatientID[w$Compliant == "1"])

    expect_setequal(adherent, pops$PP_pt$PatientID)
    expect_true(all(c("P0001", "P0003") %in% adherent))
    expect_false(any(c("P0002", "P0004") %in% adherent))
    expect_equal(w$p_marg[1], length(adherent) / 100)
})

test_that("compliance_visits carries over to the populations", {
    w <- quiet_weights(make_trial(100), level = "pt", compliance_visits = 1:3)
    expect_no_warning(
        pops <- get_comparison_populations(w, var_map = vm),
        class = "mlpscore_warning_adherence_mismatch"
    )
    expect_setequal(pops$PP_pt$PatientID, w$PatientID[w$Compliant == "1"])
})

test_that("a mismatch between weights and populations is reported", {
    dat <- make_trial(100)
    w_pt <- quiet_weights(dat, level = "pt")
    expect_warning(
        get_comparison_populations(w_pt, threshold_pt = 0.7, var_map = vm),
        class = "mlpscore_warning_adherence_mismatch"
    )
    w_obs <- quiet_weights(dat, level = "obs")
    expect_warning(
        get_comparison_populations(w_obs, threshold_obs = 0.7, var_map = vm),
        class = "mlpscore_warning_adherence_mismatch"
    )
    expect_no_warning(
        get_comparison_populations(w_obs, var_map = vm),
        class = "mlpscore_warning_adherence_mismatch"
    )
})

test_that("calibration and overlap follow the scores' target", {
    dat <- make_trial(400, levels = c("Placebo", "Drug"))
    w <- quiet_weights(dat, level = "pt", ps_target = "treatment")
    treated <- as.numeric(w$Treatment == "Drug")

    cal <- get_calibration_data(w, "ps_glm", n_bins = 1, var_map = vm)
    expect_equal(cal$observed_rate, mean(treated))
    expect_equal(attr(cal, "brier_score"), mean((treated - w$ps_glm)^2))
    expect_gt(attr(cal, "calibration_slope"), 0.5)
    expect_gt(attr(cal, "roc_auc"), 0.6)

    diag <- calculate_ps_diagnostics(w, var_map = vm)
    expect_setequal(as.character(diag$Overlap$Compliant), c("Placebo", "Drug"))
    expect_equal(plot_overlap(diag)$labels$fill, "Treatment")
})

test_that("balance tables name the covariates and handle categories and gaps", {
    dat <- data.frame(
        PatientID = 1:8,
        VisitNumber = 1,
        Treatment = rep(c("A", "B"), 4),
        Compliant = factor(rep(0:1, each = 4)),
        Adherence = 1,
        Outcome = 0,
        X1 = c(1, 2, 3, NA, 2, 3, 4, 5),
        X2 = c("a", "a", "a", "b", "a", "b", "c", "c"),
        ps_glm = 0.5,
        w_glm = c(1, 1, 1, 100, 1, 1, 1, 1)
    )
    smd <- calculate_ps_diagnostics(dat, var_map = vm)$SMD
    expect_equal(smd$Variable, c("X1", "X2", "VisitNumber"))

    # Group means are 2 and 3.5; the row with a missing X1 must not count
    expect_equal(smd$w_glm[1], 1.5 / sqrt((1 + 5 / 3) / 2))

    # The first category differs most: 3 of 4 against 1 of 4
    p <- function(x) {
        c(mean(x[1:4]), mean(x[5:8]), sqrt((var(x[1:4]) + var(x[5:8])) / 2))
    }
    by_level <- vapply(
        c("a", "b", "c"),
        function(l) {
            s <- p(as.numeric(dat$X2 == l))
            abs(s[2] - s[1]) / s[3]
        },
        numeric(1)
    )
    expect_equal(smd$Unweighted[2], max(by_level))
})

test_that("missing covariates are reported and scored data can be scored again", {
    dat <- make_trial(60)
    gaps <- dat
    gaps$X1[1:30] <- NA
    msgs <- testthat::capture_warnings(estimate_ps_and_weights(
        gaps,
        level = "pt",
        var_map = vm,
        control = ctl,
        seed = 1
    ))
    expect_true(any(grepl("could not be estimated for", msgs)))

    for (level in c("pt", "obs")) {
        once <- quiet_weights(dat, level = level)
        twice <- quiet_weights(once, level = level)
        expect_equal(names(twice), names(once))
        expect_equal(twice$ps_glm, once$ps_glm)
    }
})
