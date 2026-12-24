# Run Propensity Score Analysis on Real/Synthetic Clinical Trial Data

Run Propensity Score Analysis on Real/Synthetic Clinical Trial Data

## Usage

``` r
run_real_data_analysis(
  data = NULL,
  compliance_threshold = 0.8,
  seed = 12345,
  include_interaction = FALSE,
  ps_target = c("compliance", "completer", "treatment"),
  drop_na_outcomes = FALSE
)
```

## Arguments

- data:

  data frame, defaults to NULL (loads adherence_trial from package)

- compliance_threshold:

  numeric threshold (default 0.8)

- seed:

  integer seed (default 12345)

- include_interaction:

  logical, whether outcome models should include a Treatment-by-visit
  interaction (default FALSE)

- ps_target:

  character, `"compliance"` (default; legacy alias `"completer"`) to
  model the probability of entering the adherence analysis subset, or
  `"treatment"` for standard treatment propensity scores. See
  [`estimate_ps_and_weights`](https://jkylearmstrong.github.io/ML-PScore/reference/estimate_ps_and_weights.md).

- drop_na_outcomes:

  logical; if `TRUE`, rows with missing outcomes are dropped with a
  warning. If `FALSE` (default), the function stops to avoid silently
  switching to a complete-case analysis.

## Value

A list containing the results summary and diagnostics
