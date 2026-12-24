# Check positivity violations in propensity scores

Check positivity violations in propensity scores

## Usage

``` r
check_positivity(
  weighted_data,
  ps_col,
  trim_quantiles = c(0.01, 0.99),
  low_threshold = 0.05,
  high_threshold = 0.95,
  treatment_col = NULL,
  var_map = NULL
)
```

## Arguments

- weighted_data:

  data frame with propensity scores

- ps_col:

  character, name of the propensity score column

- trim_quantiles:

  numeric vector, quantiles for trimming identification

- low_threshold:

  numeric positivity lower threshold (default 0.05)

- high_threshold:

  numeric positivity upper threshold (default 0.95)

- treatment_col:

  character treatment column used for arm-level checks

- var_map:

  optional variable map used to infer the treatment column when
  `treatment_col` is not supplied

## Value

A list with violation counts and overlap range

## Examples

``` r
dat <- data.frame(ps_glm = c(0.1, 0.5, 0.9), Treatment = factor(c("A", "A", "B")))
check_positivity(dat, "ps_glm")
#> MLPScore Positivity Check Results
#> =================================
#> PS column:          ps_glm
#> Valid check:        TRUE
#> Total observations: 3
#> Missing values:     0
#> Overall PS range:   [0.1000, 0.9000]
#> Extreme low (< 0.050): 0 (0.00%)
#> Extreme high (> 0.950): 0 (0.00%)
#> 
#> By Treatment Arm:
#>   - Arm A:
#>     Range:              [0.1000, 0.5000]
#>     Extreme low (< 0.050): 0
#>     Extreme high (> 0.950): 0
#>   - Arm B:
#>     Range:              [0.9000, 0.9000]
#>     Extreme low (< 0.050): 0
#>     Extreme high (> 0.950): 0
```
