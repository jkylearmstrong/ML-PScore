# Generate calibration data for multiple PS methods

Generate calibration data for multiple PS methods

## Usage

``` r
get_calibration_data_multi(
  weighted_data,
  ps_cols = NULL,
  n_bins = 10,
  var_map = default_var_map()
)
```

## Arguments

- weighted_data:

  data frame with weights and scores

- ps_cols:

  character vector of PS column names (defaults to all columns matching
  '^ps\_')

- n_bins:

  integer, number of deciles

- var_map:

  list, a mapping of database columns (defaults to default_var_map())

## Value

A data frame with predicted vs observed rates for each method
