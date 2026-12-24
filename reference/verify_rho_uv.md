# Verify realized correlation between adherence and outcome random effects

Verify realized correlation between adherence and outcome random effects

## Usage

``` r
verify_rho_uv(p, n = 1000, seed = 12345)
```

## Arguments

- p:

  list of parameters

- n:

  integer, number of subjects. Pass the actual study n (e.g.,
  p\$num_patients) for a realistic assessment; the default of 1000 is
  generic.

- seed:

  integer seed for reproducible correlation checks

## Value

A list of class `mlpscore_rho_check` containing the empirical
correlation (`cor`), simulated subject-level random effects
(`simulated_effects`), the covariance matrix used (`sigma`), and the
input `n` and `seed`.
