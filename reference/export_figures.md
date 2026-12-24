# Export figures to a directory

Export figures to a directory

## Usage

``` r
export_figures(
  fig_list,
  names_list,
  dir = "figures",
  format = c("pdf", "png", "jpg", "jpeg", "svg"),
  dpi = 300,
  width = 8,
  height = 6
)
```

## Arguments

- fig_list:

  list of ggplot objects

- names_list:

  list of filenames (without extension)

- dir:

  character directory path (default "figures")

- format:

  character, one of "pdf", "png", "jpg", "jpeg", "svg" (default "pdf")

- dpi:

  numeric DPI (default 300)

- width:

  numeric width (default 8)

- height:

  numeric height (default 6)

## Value

A tibble with columns Name, Path, and Status
