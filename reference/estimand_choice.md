# Estimand Choice Helper

Returns the estimand type chosen for PS-weighted models. See
inst/ESTIMAND.md for the decision memo. Can be overridden via options:
options(MLPScore.estimand = "ITT").

## Usage

``` r
estimand_choice()
```

## Value

character string, either "ITT" or "completer"
