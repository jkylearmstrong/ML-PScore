# Create Love Plot for SMD Comparison

Create Love Plot for SMD Comparison

## Usage

``` r
plot_love(diagnostics, threshold = 0.1, order = c("unweighted", "max"))
```

## Arguments

- diagnostics:

  Output from calculate_ps_diagnostics()

- threshold:

  numeric, SMD threshold line (default 0.1)

- order:

  character, how to order variables: "unweighted" or "max"

## Value

ggplot object
