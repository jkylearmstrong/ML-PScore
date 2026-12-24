# Apply Weight Trimming

Apply Weight Trimming

## Usage

``` r
trim_weights(weighted_data, quantiles = c(0.01, 0.99), renormalize = TRUE)
```

## Arguments

- weighted_data:

  data frame with weights

- quantiles:

  numeric vector of two quantiles (default c(0.01, 0.99))

- renormalize:

  logical, whether to renormalize weights to mean 1 after trimming
  (default TRUE)
