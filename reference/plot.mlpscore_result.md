# Plot method for mlpscore_result

Plot method for mlpscore_result

## Usage

``` r
# S3 method for class 'mlpscore_result'
plot(x, type = c("love", "overlap", "ess"), var_map = default_var_map(), ...)
```

## Arguments

- x:

  object of class mlpscore_result

- type:

  character, "love", "overlap", or "ess"

- var_map:

  list, a mapping of database columns (defaults to default_var_map())

- ...:

  other arguments passed to plot_ps_diagnostics
