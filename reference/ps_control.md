# Propensity-score control settings

Propensity-score control settings

## Usage

``` r
ps_control(
  n_folds = 5,
  ps_clip_bounds = c(0.01, 0.99),
  low_threshold = 0.05,
  high_threshold = 0.95,
  trees = list(),
  xgb_cv_rounds = NULL,
  test_mode = NULL,
  known_allocation = NULL,
  tune_rf = FALSE,
  oracle_vars = NULL
)
```

## Arguments

- n_folds:

  Integer number of outer cross-fitting folds.

- ps_clip_bounds:

  Numeric length-2 vector used to clip propensity scores inside weight
  calculations.

- low_threshold:

  Numeric lower bound used by positivity diagnostics.

- high_threshold:

  Numeric upper bound used by positivity diagnostics.

- trees:

  Named list with optional entries `xgb`, `rf`, `gbm`, and `twang`.

- xgb_cv_rounds:

  Integer number of rounds used for inner XGBoost CV.

- test_mode:

  Logical override for package test mode. If `NULL`, package
  options/environment defaults are used.

- known_allocation:

  Numeric scalar or vector of marginal allocation probabilities used
  when `ps_target = "treatment"` and the true allocation is known (e.g.,
  from a randomised trial). When a scalar is supplied it is recycled to
  all rows; when a vector it must match the number of rows in the data.
  Values must be strictly between 0 and 1. When `NULL` (default), the
  marginal probability is estimated from the data.

- tune_rf:

  Logical; if `TRUE`, the random-forest `min_n` hyperparameter is
  selected via
  [`tune::tune_grid()`](https://tune.tidymodels.org/reference/tune_grid.html)
  and
  [`yardstick::roc_auc`](https://yardstick.tidymodels.org/reference/roc_auc.html)
  on an inner 3-fold CV of the full training data before cross-fitting
  begins. The candidate grid is `c(2, 5, 10, 20)` (or `c(2, 5)` in test
  mode). Requires the tune and yardstick packages. Defaults to `FALSE`.

- oracle_vars:

  Optional character vector or formula terms for fitting an oracle GLM
  comparator model with true non-linear or interaction terms. When
  `NULL` (default), no oracle GLM is fit.

## Value

A list of class `mlpscore_control`.
