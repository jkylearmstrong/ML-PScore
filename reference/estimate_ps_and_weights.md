# Fit PS models and calculate weights

Fit PS models and calculate weights

## Usage

``` r
estimate_ps_and_weights(
  dat,
  level = c("obs", "pt"),
  stabilize = TRUE,
  var_map = default_var_map(),
  compliance_threshold = 0.8,
  seed = 12345,
  ps_target = c("compliance", "completer", "treatment"),
  control = NULL,
  n_folds = NULL,
  ps_clip_bounds = NULL,
  trees_xgb = NULL,
  trees_rf = NULL,
  trees_gbm = NULL,
  nrounds_cv = NULL,
  trees_twang = NULL,
  low_threshold = 0.05,
  high_threshold = 0.95,
  known_allocation = NULL,
  compliance_visits = NULL
)
```

## Arguments

- dat:

  data.frame containing simulated longitudinal data

- level:

  character code, either "obs" for observation-level or "pt" for
  patient-level

- stabilize:

  boolean, whether to stabilize weights by marginal probability

- var_map:

  list, a mapping of database columns (defaults to default_var_map())

- compliance_threshold:

  numeric value (0 to 1) representing the compliance threshold. Defaults
  to 0.8.

- seed:

  integer seed for reproducibility. Defaults to 12345.

- ps_target:

  character, the outcome used for propensity score estimation.
  `"compliance"` (default; legacy alias `"completer"`) models the
  probability of entering the adherence-defined analysis subset given
  treatment and covariates. `"treatment"` models the probability of
  receiving a given treatment (standard IPTW), and requires exactly 2
  treatment levels. The `Compliant` column is always computed and
  included in the output for use in
  [`get_comparison_populations()`](https://jkylearmstrong.github.io/ML-PScore/reference/get_comparison_populations.md).

- control:

  Control settings created by
  [`ps_control`](https://jkylearmstrong.github.io/ML-PScore/reference/ps_control.md).

- n_folds:

  Deprecated optional override for `control$n_folds`.

- ps_clip_bounds:

  Deprecated optional override for `control$ps_clip_bounds`.

- trees_xgb:

  Deprecated optional override for `control$trees$xgb`.

- trees_rf:

  Deprecated optional override for `control$trees$rf`.

- trees_gbm:

  Deprecated optional override for `control$trees$gbm`.

- nrounds_cv:

  Deprecated optional override for `control$xgb_cv_rounds`.

- trees_twang:

  Deprecated optional override for `control$trees$twang`.

- low_threshold:

  Deprecated optional override for `control$low_threshold`.

- high_threshold:

  Deprecated optional override for `control$high_threshold`.

- known_allocation:

  Deprecated optional override for `control$known_allocation`.

- compliance_visits:

  Optional vector of visits used to decide whether a patient is adherent
  when `level = "pt"`. If not supplied, uses every visit except the
  first, the same rule as
  [`get_comparison_populations`](https://jkylearmstrong.github.io/ML-PScore/reference/get_comparison_populations.md).
  Patients with no adherence data in these visits count as non-adherent.

## Value

Augmented data frame with propensity scores and weights

## Details

With `level = "pt"`, the `Compliant` column in the output holds the
patient-level indicator that the propensity scores model, repeated on
each of the patient's rows. With `level = "obs"` it is the visit-level
column supplied in `dat`, which should equal
`Adherence >= compliance_threshold`.

With `ps_target = "treatment"`, the scores are the probability of the
second level of the treatment factor. The weights balance the arms in
the full cohort and do not correct for selection into adherence.

## Examples

``` r
set.seed(1)
dat <- data.frame(
  PatientID = paste0("P", rep(1:10, each = 2)),
  VisitNumber = rep(1:2, 10),
  Treatment = factor(rep(c("Treatment_1", "Treatment_2"), 10)),
  Age = rnorm(20, 50, 10),
  DiseaseSeverity = runif(20, 1, 10),
  ComorbidityIndex = rpois(20, 1),
  ConcurrentMedication = rbinom(20, 1, 0.3),
  SymptomScore = rnorm(20, 10, 3),
  Adherence = runif(20, 0.4, 1),
  Outcome = rnorm(20, 10, 2)
)
dat$Compliant <- factor(as.integer(dat$Adherence >= 0.8), levels = c(0, 1))
weighted <- estimate_ps_and_weights(dat, level = "obs", seed = 3)
#> Warning: n_folds=5 with n_patients=10 gives <=5 patients per fold. XGBoost inner CV may fail. Reducing n_folds to 2.
#> Warning: glm.fit: algorithm did not converge
#> Warning: glm.fit: fitted probabilities numerically 0 or 1 occurred
#> Warning: glm.fit: algorithm did not converge
#> Warning: glm.fit: fitted probabilities numerically 0 or 1 occurred
#> Warning: Extreme class imbalance (minority class size = 2 < 10). Using GLM predictions for ps_twang.
#> Warning: Extreme class imbalance (minority class size = 2 < 10). Using GLM predictions for ps_twang.
#> Warning: There were 3 warnings in `dplyr::mutate()`.
#> The first warning was:
#> ℹ In argument: `w_glm = compute_stabilized_weights(...)`.
#> Caused by warning:
#> ! clip_bounds [0.01, 0.99] are compressing 70.0% of propensity scores (14 of 20 observations).
#> ℹ This level of clipping suggests a severe positivity (overlap) violation. Run check_positivity() to diagnose the issue. Consider widening clip_bounds with caution, trimming non-overlapping units, or reconsidering covariate balance.
#> ℹ Run `dplyr::last_dplyr_warnings()` to see the 2 remaining warnings.
head(weighted)
#> MLPScore Result Object (data.frame subclass)
#> =========================================
#> Analysis level:      obs
#> Propensity target:   compliance
#> Estimand label:      per-visit adherent contrast (legacy PP_obs)
#> Observations:        6
#> 
#> Propensity Score Clipping Rates:
#>       Method Clipped_Low Clipped_High
#>       ps_glm 11 (55.00%)   3 (15.00%)
#>  ps_baseline  7 (35.00%)   3 (15.00%)
#>       ps_gbm   0 (0.00%)    0 (0.00%)
#>       ps_xgb   0 (0.00%)    0 (0.00%)
#>        ps_rf   0 (0.00%)    0 (0.00%)
#>     ps_twang 11 (55.00%)   3 (15.00%)
#> 
#> Weight Distribution Diagnostics:
#>      Weight   Min    Max  Mean ESS
#>       w_glm 0.446 20.000 4.061 1.5
#>  w_baseline 0.358 20.000 3.944 1.4
#>       w_gbm 0.998  1.020 1.006 6.0
#>       w_xgb 1.000  1.000 1.000 6.0
#>        w_rf 0.995  1.003 1.000 6.0
#>     w_twang 0.446 20.000 4.061 1.5

# Example showing Random Forest detecting non-linear XOR interactions
# which logistic regression (GLM) fails to capture:
set.seed(42)
n_pat <- 200
x1 <- rnorm(n_pat)
x2 <- rnorm(n_pat)
p_true <- 1 / (1 + exp(-3.0 * (x1 * x2)))
comp <- rbinom(n_pat, 1, p_true)
df_xor <- data.frame(
  ID = paste0("P", 1:n_pat), Visit = 1, Trt = "A",
  X1 = x1, X2 = x2, Compliant = factor(comp, levels = c(0, 1)),
  Adherence = comp, Outcome = rnorm(n_pat)
)
v_map <- default_var_map(
  id = "ID", visit = "Visit", treatment = "Trt",
  outcome = "Outcome", adherence = "Adherence",
  matching_features = c("X1", "X2")
)
weighted_xor <- estimate_ps_and_weights(
  df_xor, level = "pt", var_map = v_map,
  control = ps_control(n_folds = 2, test_mode = TRUE), seed = 42
)
#> Warning: variable 1: Trt has no variation.
#> Warning: twang::ps failed: n.tress must be at least n.grid times n.keep. Using glm predictions for ps_twang.
#> Warning: variable 1: Trt has no variation.
#> Warning: twang::ps failed: n.tress must be at least n.grid times n.keep. Using glm predictions for ps_twang.
#> Warning: There was 1 warning in `dplyr::mutate()`.
#> ℹ In argument: `w_rf = compute_stabilized_weights(...)`.
#> Caused by warning:
#> ! clip_bounds [0.01, 0.99] are compressing 23.0% of propensity scores (46 of 200 observations).
#> ℹ This level of clipping suggests a severe positivity (overlap) violation. Run check_positivity() to diagnose the issue. Consider widening clip_bounds with caution, trimming non-overlapping units, or reconsidering covariate balance.
# Check ROC-AUC (Random Forest detects the interaction, GLM fails)
cal_glm <- get_calibration_data(weighted_xor, "ps_glm", var_map = v_map)
cal_rf  <- get_calibration_data(weighted_xor, "ps_rf", var_map = v_map)
attr(cal_glm, "roc_auc")
#> [1] 0.4829483
attr(cal_rf, "roc_auc")
#> [1] 0.730023
```
