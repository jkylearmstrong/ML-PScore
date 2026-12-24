# Calculate PS diagnostics (SMD, ESS, Overlap)

Calculates Standardized Mean Differences (SMD), Effective Sample Size
(ESS), and propensity score overlap. For weighted variance, an unbiased
estimator (Lumley, 2004) is used.

## Usage

``` r
calculate_ps_diagnostics(
  weighted_data,
  var_map = default_var_map(),
  smd_categorical_method = c("max", "mean"),
  group_col = NULL,
  smd_denominator = c("pooled", "treated", "control")
)
```

## Arguments

- weighted_data:

  data frame with weights and propensity scores.

- var_map:

  list, a mapping of database columns (defaults to
  [`default_var_map()`](https://jkylearmstrong.github.io/ML-PScore/reference/default_var_map.md)).

- smd_categorical_method:

  character, method for summarizing SMD of categorical variables.
  `"max"` (default) uses the maximum absolute SMD among the categories,
  whereas `"mean"` uses the mean absolute SMD.

- group_col:

  character, name of column to group by for balance assessment.

- smd_denominator:

  character, standard deviation denominator for SMD calculation. Either
  `"pooled"` (default), `"treated"`, or `"control"`.

## Value

A list containing SMD table, ESS table, and overlap data. The
`Compliant` column of the overlap data holds the values of `group_col`,
which is the treatment column when the scores were estimated with
`ps_target = "treatment"`.

## References

Lumley, T. (2004). Analysis of Complex Survey Samples. Journal of
Statistical Software.
