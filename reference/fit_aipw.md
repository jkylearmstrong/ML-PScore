# Augmented Inverse Probability Weighting Estimator

Implements the doubly-robust augmented IPW (AIPW) estimator using the
efficient influence function. The estimator is consistent when *either*
the propensity score model *or* the outcome regression model is
correctly specified (but not necessarily both).

## Usage

``` r
fit_aipw(
  data,
  ps_col,
  var_map = default_var_map(),
  outcome_model_formula = NULL,
  ps_clip_bounds = c(0.01, 0.99),
  df = NULL,
  cross_fit = TRUE,
  n_folds = 5,
  seed = 12345,
  allow_cross_fit_ps = FALSE
)
```

## Arguments

- data:

  data frame with PS, weights, and outcomes

- ps_col:

  name of PS column. The scores must be the probability of being in the
  second level of the treatment factor, as returned by
  `estimate_ps_and_weights(ps_target = "treatment")`. Scores estimated
  with `ps_target = "compliance"` are rejected.

- var_map:

  variable mapping

- outcome_model_formula:

  optional formula for outcome model

- ps_clip_bounds:

  numeric vector of length 2, bounds to clip propensity scores. Defaults
  to `c(0.01, 0.99)`.

- df:

  degrees of freedom for student-t based confidence intervals. If NULL,
  normal approximation is used.

- cross_fit:

  Logical; if `TRUE` (default), nuisance outcome models are fit by
  cross-fitting rather than on the sample as a whole.

- n_folds:

  Integer number of cross-fitting folds.

- seed:

  Optional seed used when constructing cross-fitting folds.

- allow_cross_fit_ps:

  Logical; if `TRUE`, indicates that the propensity scores in `ps_col`
  are cross-fitted (i.e., computed out-of-fold). Since propensity score
  estimation is decoupled from outcome model estimation, setting this to
  `TRUE` assumes that the input `ps_col` already contains cross-fit
  propensity scores, and they will be used as-is. If `FALSE` (default),
  in-sample or pre-computed propensity scores are used (a hybrid
  approach).

## Value

A list with AIPW estimate, standard error, confidence intervals, scores,
and model

## Details

**Distinction from regression-with-PS-covariate:** `fit_aipw` provides
double robustness via the augmentation term; the closely related
[`fit_ps_covariate_adjustment`](https://jkylearmstrong.github.io/ML-PScore/reference/fit_ps_covariate_adjustment.md)
function (whose results appear as `PS_adj_*` in summaries) simply adds
the PS as a covariate and is *not* doubly robust.

This function uses cross-fitted nuisance outcome models by default.
Standard errors are computed using the influence function; if
patient-level clustering is detected in the data (identified by
`var_map$id`), a cluster-sum sandwich influence function is used for
robust inference.

## See also

[`fit_ps_covariate_adjustment`](https://jkylearmstrong.github.io/ML-PScore/reference/fit_ps_covariate_adjustment.md)
for the non-doubly-robust regression-with-PS-covariate alternative.
