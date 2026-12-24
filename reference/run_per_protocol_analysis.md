# Run Per-Protocol Analysis at Multiple Adherence Cutoffs

Automates the full propensity-score pipeline (PS estimation, population
extraction, and outcome comparison) across a vector of adherence
cutoffs. For each cutoff, the `Compliant` indicator is recomputed,
propensity scores are re-estimated, and results are returned as a named
list.

## Usage

``` r
run_per_protocol_analysis(
  dat,
  cutoffs = c(0.7, 0.8, 0.9),
  level = c("pt", "obs"),
  var_map = default_var_map(),
  ps_target = c("compliance", "completer", "treatment"),
  control = NULL,
  seed = 12345,
  include_interaction = FALSE,
  adjust_multiplicity = FALSE,
  adjust_method = "holm",
  estimate_aipw = FALSE,
  corstr = NULL,
  ps_clip_bounds = c(0.01, 0.99),
  adjust_methods = NULL,
  ps_inference = c("analytic", "bootstrap"),
  bootstrap_reps = 200,
  bootstrap_seed = NULL,
  sandwich_lme4 = FALSE
)
```

## Arguments

- dat:

  data frame with longitudinal data (compatible with
  `estimate_ps_and_weights`).

- cutoffs:

  numeric vector of adherence cutoffs (between 0 and 1) to sweep.
  Defaults to `c(0.7, 0.8, 0.9)`.

- level:

  character, `"pt"` (patient-level, default) or `"obs"`
  (observation-level).

- var_map:

  list, variable mapping (defaults to
  [`default_var_map()`](https://jkylearmstrong.github.io/ML-PScore/reference/default_var_map.md)).

- ps_target:

  character, `"compliance"` (default; legacy alias `"completer"`) to
  model propensity for entering the adherence-defined analysis subset,
  or `"treatment"` for standard treatment PS. See
  [`estimate_ps_and_weights`](https://jkylearmstrong.github.io/ML-PScore/reference/estimate_ps_and_weights.md).

- control:

  Control settings created by
  [`ps_control`](https://jkylearmstrong.github.io/ML-PScore/reference/ps_control.md).

- seed:

  integer seed for reproducibility. Defaults to 12345.

- include_interaction:

  logical, whether to include a Treatment-by-visit interaction in
  outcome models. Defaults to FALSE.

- adjust_multiplicity:

  logical, whether to perform Holm-Bonferroni p-value adjustment for
  multiplicity across cutoffs and estimators. Defaults to FALSE.

- adjust_method:

  character, method for multiplicity adjustment (passed to `p.adjust`).
  Defaults to `"holm"`.

- estimate_aipw:

  logical, whether to estimate AIPW. Requires `ps_target = "treatment"`.
  Defaults to FALSE.

- corstr:

  character, optional correlation structure for GEE models.

- ps_clip_bounds:

  numeric vector of length 2, bounds to clip propensity scores. Defaults
  to `c(0.01, 0.99)`.

- adjust_methods:

  character vector of Method names to include in the multiplicity
  family. If `NULL` (default), all calculated methods are adjusted.

- ps_inference:

  character string passed to
  [`summarize_comparisons`](https://jkylearmstrong.github.io/ML-PScore/reference/summarize_comparisons.md).

- bootstrap_reps:

  Integer number of bootstrap replicates when
  `ps_inference = "bootstrap"`.

- bootstrap_seed:

  Optional bootstrap seed passed to
  [`summarize_comparisons`](https://jkylearmstrong.github.io/ML-PScore/reference/summarize_comparisons.md).

- sandwich_lme4:

  Logical, whether to use sandwich variance estimation for lme4 models.
  Defaults to FALSE.

## Value

A named list with one entry per cutoff (names are `"cutoff_0.7"`,
`"cutoff_0.8"`, etc.). Each entry is itself a list with:

- cutoff:

  The adherence cutoff value used.

- weighted_data:

  Augmented data frame with PS and weights.

- populations:

  Comparison populations (ITT, PP_pt, PP_obs).

- results:

  Outcome comparison results data frame.

## Details

This runs all analyses for multiple adherence thresholds (e.g., 0.70,
0.80, and 0.90) in a single function call.

When `adjust_multiplicity = TRUE`, the family of hypotheses adjusted for
multiplicity via `adjust_method` spans all combinations of cutoffs,
terms, and estimators by default (or the subset specified in
`adjust_methods`). Note that since these estimators are highly
correlated (using overlapping data and methods), the adjustment may be
conservative.

**Methodological Caveat:** PP_obs weighting in this package is
cross-sectional/per-visit, not cumulative-IPCW. It corrects for the
current visit's selection into compliance on its own margin, but does
not accumulate compliance histories across visits.

## Examples

``` r
if (FALSE) { # \dontrun{
# Requires pslongSim for simulation data generation
# sim_data <- pslongSim::generate_longitudinal_data(...)
pp_results <- run_per_protocol_analysis(sim_data, cutoffs = c(0.7, 0.8, 0.9))
lapply(pp_results, function(x) x$results[, c("Method", "Term", "Estimate")])
} # }
```
