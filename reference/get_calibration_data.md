# Generate calibration data for PS models

Generate calibration data for PS models

## Usage

``` r
get_calibration_data(
  weighted_data,
  ps_col,
  n_bins = 10,
  var_map = default_var_map()
)
```

## Arguments

- weighted_data:

  data frame with weights and scores

- ps_col:

  character, name of the PS column

- n_bins:

  integer, number of deciles

- var_map:

  list, a mapping of database columns (defaults to default_var_map())

## Value

A data frame with predicted vs observed rates. The observed rate is the
share of adherent rows or, when the scores were estimated with
`ps_target = "treatment"`, the share of rows in the second treatment
arm.
