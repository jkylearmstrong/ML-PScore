# Extract Comparison Populations for Analysis

Subsets the data into ITT, Per-Protocol Patient-level (PP_pt), and
Per-Protocol Observation-level (PP_obs) comparison populations.

## Usage

``` r
get_comparison_populations(
  weighted_data,
  threshold_pt = 0.8,
  threshold_obs = 0.8,
  compliance_visits = NULL,
  obs_compliance_visits = NULL,
  renormalize_weights = TRUE,
  var_map = default_var_map()
)
```

## Arguments

- weighted_data:

  Augmented data frame from `estimate_ps_and_weights`.

- threshold_pt:

  Numeric compliance threshold for PP_pt (default 0.8).

- threshold_obs:

  Numeric compliance threshold for PP_obs (default 0.8).

- compliance_visits:

  Optional numeric vector of visits used for PP_pt compliance check. If
  not supplied, uses the visits recorded by `estimate_ps_and_weights`
  or, failing that, all visits except the baseline/first visit.

- obs_compliance_visits:

  Optional numeric vector of visits used for PP_obs compliance check. If
  not supplied, uses all visits in the data.

- renormalize_weights:

  Logical; if `TRUE` (default), re-normalizes PS weights within PP
  populations.

- var_map:

  Named list mapping variable names (defaults to
  [`default_var_map()`](https://jkylearmstrong.github.io/ML-PScore/reference/default_var_map.md)).

## Value

A list containing three data frames: `ITT`, `PP_pt`, and `PP_obs`.

## Details

**Estimand & Weighting Assumptions:**

- `PP_obs` weighting is cross-sectional/per-visit and *not* cumulative
  IPCW (Inverse Probability of Censoring Weighting). The weights adjust
  for selection into compliance at each visit on its own margin, but do
  not accumulate compliance histories across visits. This estimates a
  specific per-visit per-protocol estimand under the assumption of no
  unmeasured time-varying confounding.

- Standard errors computed for weighted models (e.g. via
  [`survey::svyglm`](https://rdrr.io/pkg/survey/man/svyglm.html) or GEE)
  treat the propensity score weights as fixed/known. This standard
  simplification assumes correct model specification and may understate
  uncertainty in small samples if the models are misspecified.
