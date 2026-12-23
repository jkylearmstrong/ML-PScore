MLPScore
================

- [MLPScore](#mlpscore)
  - [Related Packages](#related-packages)
- [Overview](#overview)
  - [Example](#example)
  - [Recent pre-1.0 hardening](#recent-pre-10-hardening)
- [Running Simulations and Analyses](#running-simulations-and-analyses)
- [Analyzing Custom/External
  Datasets](#analyzing-customexternal-datasets)
- [Built-in Example Datasets](#built-in-example-datasets)
- [Interactive Shiny Dashboard](#interactive-shiny-dashboard)
- [Development](#development)

<!-- README.md is generated from README.Rmd. Please edit that file -->

# MLPScore

<!-- badges: start -->

[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![License:
MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![R](https://img.shields.io/badge/R-%3E%3D%204.1.0-blue)](https://www.r-project.org/)
[![Quarto](https://img.shields.io/badge/quarto-enabled-blue?logo=quarto&logoColor=white)](https://quarto.org/)
[![GitHub
Repo](https://img.shields.io/badge/GitHub-ML--PScore-red?logo=github)](https://github.com/jkylearmstrong/ML-PScore)
<!-- badges: end -->

For details on the architecture and division of labor between `MLPScore`
and `pslongSim`, see [SEPARATION_NOTES.md](SEPARATION_NOTES.md).

## Related Packages

`MLPScore` is the *estimation* half of a two-package design:

- [`pslongSim`](https://github.com/jkylearmstrong/pslongSim) — simulates
  longitudinal clinical-trial cohorts (adherence, biomarkers, outcomes)
  and hosts the comparative orchestration pipeline
  (`mlpscore_pipeline/`).
- **MLPScore** (this package) — ML propensity score estimation (GLM,
  GBM, XGBoost, TWANG, cross-fitting), weighting, AIPW outcome models,
  and diagnostics.

Dependency contract: `pslongSim` depends on `MLPScore` via `Suggests` to
run its comparative pipeline; `MLPScore` has **zero dependency** on
`pslongSim` in any `DESCRIPTION` field, ensuring a strictly 1-way,
acyclic dependency structure — enforced by
`tests/testthat/test-namespace-hygiene.R`. Legacy pre-split simulation
code is archived under `analysis/legacy/` for reference only.

# Overview

In a longitudinal trial, adherence can change from visit to visit. An
intent-to-treat (ITT) analysis keeps every randomized patient. A
per-protocol (PP) analysis keeps only adherent patients or visits, which
can introduce selection bias because adherent patients differ from the
rest.

`MLPScore` models the probability of treatment, or of entering an
adherence-defined subset, and uses it to weight or adjust the outcome
analysis. The propensity models are logistic regression, gradient
boosting (`gbm`, `xgboost`, and `twang`), and random forests.

## Example

`sim_data` is a simulated three-arm trial. The true effects relative to
`Treatment_1` are 1 for `Treatment_2` and 2 for `Treatment_3`.

``` r
library(MLPScore)

vm <- default_var_map(
  matching_features = c("Age", "GenderMale", "BaselineBiomarker"),
  repeated_features = c("SideEffect", "Biomarker")
)

weighted <- estimate_ps_and_weights(sim_data, level = "pt", var_map = vm, seed = 1)
pops <- get_comparison_populations(weighted, var_map = vm)
res <- summarize_comparisons(weighted, pops, level = "pt", var_map = vm,
                             include_interaction = FALSE)

shown <- c("ITT", "Naive_unweighted", "PS_glm", "PS_xgb", "PS_rf")
knitr::kable(res[res$Method %in% shown, c("Method", "Term", "Estimate", "StdError")],
             digits = 2, row.names = FALSE)
```

| Method           | Term        | Estimate | StdError |
|:-----------------|:------------|---------:|---------:|
| ITT              | Treatment_2 |     1.05 |     0.16 |
| ITT              | Treatment_3 |     2.02 |     0.16 |
| Naive_unweighted | Treatment_2 |     1.04 |     0.19 |
| Naive_unweighted | Treatment_3 |     2.01 |     0.18 |
| PS_glm           | Treatment_2 |     1.05 |     0.19 |
| PS_glm           | Treatment_3 |     1.99 |     0.19 |
| PS_xgb           | Treatment_2 |     1.04 |     0.19 |
| PS_xgb           | Treatment_3 |     1.99 |     0.19 |
| PS_rf            | Treatment_2 |     1.01 |     0.19 |
| PS_rf            | Treatment_3 |     1.99 |     0.19 |

This is one simulated trial, so it shows the workflow and does not rank
the methods.

## Recent pre-1.0 hardening

- Canonicalized adherence-selection weighting as
  `ps_target = "compliance"` while retaining `"completer"` as a legacy
  alias.
- Added `ps_control()` so cross-fitting, clipping, positivity
  thresholds, and learner settings are configured in one object.
- Cross-fitted the AIPW nuisance outcome models by default and added
  optional bootstrap PS-weighted inference.
- Added stricter result constructors plus broom methods for
  `mlpscore_result` and `mlpscore_summary`.
- Consolidated all `@importFrom` directives into `MLPScore-package.R`;
  decomposed the propensity-score fold loop into seven per-model
  helpers; replaced all hardcoded `1.96` critical values with
  sample-size-aware t/normal quantiles; eliminated `<<-` scoping hazard
  in robust SE fallback; and extracted scenario magic numbers into named
  constants.

# Running Simulations and Analyses

The simulation orchestration and report assets have been moved to
[`pslongSim`](https://github.com/jkylearmstrong/pslongSim) to keep
**MLPScore** focused on method/package functionality.

Use `pslongSim` for simulation sweeps (`targets` pipeline, parameter
workbook, and generated analysis assets), and use **MLPScore** for
estimation, diagnostics, and trial-data workflows.

Core trial analyses and examples remain available in this package as
vignettes: - **Tutorial**: `mlpscore-tutorial.Rmd` - **Vignette 1**:
Trial Analysis (`vignette-1-trial-analysis.Rmd`) - **Vignette 2**:
Correlation Simulation Analysis (`vignette-2-corr-simulation.Rmd`) -
**Vignette 3**: Automated Analysis Wrapper
(`vignette-3-pipeline-wrapper.Rmd`)

------------------------------------------------------------------------

# Analyzing Custom/External Datasets

This package supports evaluating custom, external datasets (e.g., from
an actual clinical trial) without needing them to strictly adhere to the
simulation’s naming conventions.

To run an external dataset through the propensity score analysis, use
the `var_map` argument:

Your data needs a 0/1 compliance column (named `Compliant` by default)
that is 1 when the visit’s adherence is at or above the threshold.

``` r
library(MLPScore)

# Mark adherent visits
my_clinical_data$Compliant <- as.integer(my_clinical_data$PillCount >= 0.8)

# 1. Define your variable mapping
my_var_map <- default_var_map(
  id = "SubjectID",
  visit = "VisitNum",
  treatment = "TrtGroup",
  outcome = "FinalScore",
  adherence = "PillCount",
  matching_features = c("Age", "BMI", "BaselineSeverity"),
  repeated_features = c("TimeVaryingCovariate")
)

# 2. Configure the weighting workflow
ctl <- ps_control(
  n_folds = 5,
  ps_clip_bounds = c(0.01, 0.99)
)

# 3. Run the estimation
weighted_data <- estimate_ps_and_weights(
  my_clinical_data,
  level = "obs",
  var_map = my_var_map,
  ps_target = "compliance",
  control = ctl
)

# 4. Get populations & summarize
pops <- get_comparison_populations(weighted_data, var_map = my_var_map)
results <- summarize_comparisons(
  weighted_data,
  pops,
  level = "obs",
  var_map = my_var_map,
  include_interaction = FALSE,
  ps_inference = "bootstrap",
  bootstrap_reps = 200
)

print(results)
```

The weights above use the probability of *adherence*. The doubly robust
AIPW estimator needs the probability of *treatment* instead, so estimate
those scores separately. It works for two-arm trials and estimates the
treatment effect in the full intent-to-treat cohort:

``` r
treatment_scores <- estimate_ps_and_weights(
  my_clinical_data,
  level = "obs",
  var_map = my_var_map,
  ps_target = "treatment",
  control = ctl
)

aipw <- fit_aipw(treatment_scores, ps_col = "ps_glm", var_map = my_var_map)
aipw[c("estimate", "se", "ci")]
```

------------------------------------------------------------------------

# Built-in Example Datasets

Every packaged dataset is simulated with
[`pslongSim`](https://github.com/jkylearmstrong/pslongSim). None
contains patient data.

1.  **`sim_data`**: Three-arm trial with mean adherence of about 80%
    (900 rows, 11 variables).
2.  **`adherence_trial`**: Two-arm trial with two adherence measures,
    the default for `run_real_data_analysis()` (750 rows, 11 variables).
3.  **`corr_simulation`**: Two-arm trials at five levels of unmeasured
    confounding (5,000 rows, 12 variables).

``` r
library(MLPScore)
data(sim_data)
head(sim_data)
```

The code that generates them is in
[`data-raw/example_data.R`](data-raw/example_data.R).

# Interactive Shiny Dashboard

An interactive dashboard for analyzing propensity scores and visualizing
covariate balance on the `adherence_trial` dataset is included in the
package. As of v0.9.15, `shiny` and `bslib` are suggested (not required)
dependencies, so install them once before first use:

``` r
install.packages(c("shiny", "bslib"))
library(MLPScore)
run_app()
```

# Development

`MLPScore` is developed **independently** of `pslongSim` — each repo
releases on its own cadence and neither requires lockstep changes in the
other.

Ground rules for contributors:

1.  **Zero dependency on `pslongSim` in `MLPScore`’s `DESCRIPTION`.**
    `MLPScore` maintains zero dependency on `pslongSim`, while
    `pslongSim` suggests `MLPScore` to analyze generated datasets,
    ensuring a strictly 1-way acyclic dependency graph. Tests and
    vignettes run on packaged datasets (`sim_data`, `adherence_trial`,
    `corr_simulation`) and mock helpers in
    `tests/testthat/helper-fixtures.R`.
2.  **Keep UI/IO packages in Suggests.** `shiny`, `bslib`, `gt`,
    `readxl`, `knitr` must stay out of Imports; guard usage with
    `requireNamespace()`.
3.  **New estimation methods** go in `R/`, exported via roxygen, with
    diagnostics support (`calculate_ps_diagnostics`, `plot_*`) and
    tests. If pslongSim’s pipeline should compare the new method, that
    wiring happens in the *pslongSim* repo, not here.
4.  **Release process**: `Rscript release_workflow.R` prints the 10-step
    checklist (test → NEWS/README → version → document/pkgdown → check →
    commit → tag → push).
5.  **Never commit patient data.** Example data must come from
    `data-raw/example_data.R`. `tests/testthat/test-example-data.R`
    fails if any other dataset or raw data file is added.
6.  **Backlog**: see [TODO.md](TODO.md).
