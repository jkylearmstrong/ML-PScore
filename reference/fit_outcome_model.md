# Fit Outcome Model

Fits a weighted or unweighted outcome model using mixed-effects
(lmer/glmer), standard regression (lm/glm), or survey-weighted
regression (svyglm).

## Usage

``` r
fit_outcome_model(
  data,
  formula_rhs,
  var_map,
  is_binary,
  weight_col = NULL,
  corstr = NULL
)
```

## Arguments

- data:

  A data frame containing the variables.

- formula_rhs:

  Character string representing the right-hand side of the formula.

- var_map:

  Named list mapping variable names.

- is_binary:

  Logical indicating whether the outcome is binary.

- weight_col:

  Optional character string specifying the weights column.

- corstr:

  Optional character string specifying the correlation structure for GEE
  models.

## Value

A fitted model object, or NULL if fitting fails.
