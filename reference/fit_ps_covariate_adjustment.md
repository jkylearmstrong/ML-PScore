# Regression Adjustment with Propensity Score as Covariate

This function implements a regression-based adjustment strategy by
including the estimated propensity score as an additional covariate in
the outcome regression model.

## Usage

``` r
fit_ps_covariate_adjustment(
  data,
  ps_col,
  var_map = default_var_map(),
  outcome_type = NULL,
  include_interaction = TRUE,
  corstr = NULL
)
```

## Arguments

- data:

  data frame with PS and outcomes

- ps_col:

  column name of propensity score

- var_map:

  list, a mapping of database columns

- outcome_type:

  character string representing type of outcome ("continuous" or
  "binary").

- include_interaction:

  logical, whether to include Treatment \* VisitNumber interaction
  (default TRUE)

- corstr:

  character string representing correlation structure for GEE models

## Details

**This is NOT doubly-robust AIPW.** Including the PS as a covariate
provides bias reduction only when the outcome model is correctly
specified; it does not provide the double-robustness property of the
augmented inverse-probability weighting estimator. For a doubly-robust
estimator (consistent when either the PS *or* outcome model is correct)
use
[`fit_aipw`](https://jkylearmstrong.github.io/ML-PScore/reference/fit_aipw.md)
instead. Results from this function appear under `PS_adj_*` labels in
the summary to make the distinction visible.

## See also

[`fit_aipw`](https://jkylearmstrong.github.io/ML-PScore/reference/fit_aipw.md)
for the doubly-robust augmented IPW estimator.
