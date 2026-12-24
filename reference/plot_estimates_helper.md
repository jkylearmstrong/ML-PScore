# Plot Estimates Helper

Shared plotting helper for Figures 1, 2, and 3.

## Usage

``` r
plot_estimates_helper(
  results_summary,
  true_effects,
  level_filter = NULL,
  methods_filter = NULL,
  exclude_itt = FALSE,
  title = "",
  subtitle = ""
)
```

## Arguments

- results_summary:

  summary data frame

- true_effects:

  named vector of true effects

- level_filter:

  character code, "pt" or "obs"

- methods_filter:

  character vector of methods to include

- exclude_itt:

  boolean, whether to exclude ITT method

- title:

  character title

- subtitle:

  character subtitle

## Value

A ggplot object
