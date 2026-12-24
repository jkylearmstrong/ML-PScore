# Fits GLM, Baseline GLM, GBM, XGBoost, Random Forest, and TWANG models across cross-fitting folds to estimate propensity scores.

Fits GLM, Baseline GLM, GBM, XGBoost, Random Forest, and TWANG models
across cross-fitting folds to estimate propensity scores.

## Usage

``` r
fit_ps_models_crossfit(
  fit_dat,
  ps_outcome_col,
  ps_vars,
  ps_recipe,
  baseline_recipe = NULL,
  control = ps_control(),
  var_map = default_var_map(),
  ps_target = c("compliance", "completer", "treatment"),
  n_folds = NULL,
  is_test_mode = NULL
)
```

## Arguments

- fit_dat:

  Data frame to fit models on.

- ps_outcome_col:

  Character column name for the propensity score outcome.

- ps_vars:

  Character vector of predictor variables for the PS models.

- ps_recipe:

  Recipe object for preprocessing PS variables.

- baseline_recipe:

  Recipe object for preprocessing baseline variables (optional if
  `ps_target = "treatment"`).

- control:

  Control settings created by
  [`ps_control`](https://jkylearmstrong.github.io/ML-PScore/reference/ps_control.md).

- var_map:

  Named list mapping variable names (defaults to
  [`default_var_map()`](https://jkylearmstrong.github.io/ML-PScore/reference/default_var_map.md)).

- ps_target:

  Character; either `"compliance"` (legacy alias: `"completer"`) or
  `"treatment"`.

- n_folds:

  Deprecated optional override for `control$n_folds`.

- is_test_mode:

  Deprecated optional override for `control$test_mode`.

## Value

A data frame of estimated propensity scores with columns: `ps_glm`,
`ps_baseline`, `ps_gbm`, `ps_xgb`, `ps_rf`, and `ps_twang`.
