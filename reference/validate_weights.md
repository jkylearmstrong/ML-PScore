# Validate Weight Vector Safety

Validates that weights are numeric, non-negative, non-infinite, and not
all zero.

## Usage

``` r
validate_weights(
  weights,
  context = "weights",
  allow_na = FALSE,
  allow_infinite = FALSE
)
```

## Arguments

- weights:

  numeric vector of weights.

- context:

  character, description of the weights vector.

- allow_na:

  logical, whether missing values are allowed.

- allow_infinite:

  logical, whether infinite values are allowed.

## Value

The weights vector (invisibly) if valid.
