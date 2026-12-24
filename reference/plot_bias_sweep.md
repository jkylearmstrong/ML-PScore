# Plot Bias Across Scenarios (Generic for Fig 4, 5, 6, 7)

Plot Bias Across Scenarios (Generic for Fig 4, 5, 6, 7)

## Usage

``` r
plot_bias_sweep(all_results, true_effects, x_var, facet_var = "Term")
```

## Arguments

- all_results:

  bound results from tar_combine

- true_effects:

  named vector of true effects (e.g., c(Treatment_2 = 0.2, Treatment_3 =
  0.5))

- x_var:

  variable for x-axis (e.g., "rho_uv" or "observed_adherence_rate")

- facet_var:

  variable to facet by (e.g., "Term")
