# Compute stabilized or unstabilized weights from propensity scores

Compute stabilized or unstabilized weights from propensity scores

## Usage

``` r
compute_stabilized_weights(ps, p_marg, y, clip_bounds, stabilize = TRUE)
```

## Arguments

- ps:

  numeric vector of propensity scores

- p_marg:

  numeric vector or scalar of marginal probabilities

- y:

  numeric vector of indicators (treatment or compliance)

- clip_bounds:

  numeric vector of length 2, bounds for clipping the propensity score

- stabilize:

  logical, whether to compute stabilized weights (default TRUE)

## Value

A numeric vector of computed weights
