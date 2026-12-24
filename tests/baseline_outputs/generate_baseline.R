# tests/baseline_outputs/generate_baseline.R
# ---------------------------------------------------------------------------
# Task 0.1 — Generate deterministic regression baseline
#
# Run this script once before applying any code fixes to capture the
# pre-fix behaviour as a quantitative reference point.
#
# Usage:
#   Rscript tests/baseline_outputs/generate_baseline.R
#   # or interactively:
#   source("tests/baseline_outputs/generate_baseline.R")
# ---------------------------------------------------------------------------

devtools::load_all()

p <- list(
    num_patients = 200,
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
seed <- 2026L
n_reps <- 50L

set.seed(seed)
dat <- run_simulation(p, seed = seed)
weighted <- estimate_ps_and_weights(dat, level = "pt", seed = seed + 1L)
populations <- get_comparison_populations(weighted)
summary_df <- summarize_comparisons(weighted, populations, level = "pt")
rep_results <- run_replicated_scenario(
    p,
    n_reps = n_reps,
    level = "pt",
    seed_base = seed
)
perf_metrics <- compute_performance_metrics(
    rep_results,
    true_effects = get_true_effects(p),
    z_crit = 1.96
)

baseline <- list(
    weighted_data = weighted,
    populations = populations,
    summary_df = summary_df,
    performance_metrics = perf_metrics
)

outdir <- file.path("tests", "baseline_outputs")
if (!dir.exists(outdir)) {
    dir.create(outdir, recursive = TRUE)
}
outfile <- file.path(outdir, "pre_fix.rds")
saveRDS(baseline, outfile)
message("Saved baseline to: ", outfile)
