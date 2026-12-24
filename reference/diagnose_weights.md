# Comprehensive Weight Diagnostics

Computes summary statistics, range, coefficient of variation, and
Effective Sample Size (ESS) for propensity score weights.

## Usage

``` r
diagnose_weights(weights, label = "weights")
```

## Arguments

- weights:

  numeric vector of weights.

- label:

  character, label for the weight column/method.

## Value

A tibble with diagnostic summary statistics.
