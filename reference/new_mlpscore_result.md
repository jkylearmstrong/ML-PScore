# Construct an mlpscore_result Object

Construct an mlpscore_result Object

## Usage

``` r
new_mlpscore_result(
  x,
  outcome_type,
  weighting_level,
  ps_target,
  estimand_label,
  var_map,
  control,
  degenerate_compliance = FALSE,
  true_effects = NULL,
  positivity_check = NULL,
  clipping_info = NULL,
  tuning_info = NULL,
  trim_info = NULL,
  compliance_threshold = NULL,
  source_call = NULL,
  compliance_visits = NULL
)
```

## Arguments

- x:

  data frame

- outcome_type:

  character

- weighting_level:

  character

- ps_target:

  character

- estimand_label:

  character

- var_map:

  list

- control:

  mlpscore_control

- degenerate_compliance:

  logical

- true_effects:

  numeric or NULL

- positivity_check:

  list or NULL

- clipping_info:

  list or NULL

- tuning_info:

  list or NULL

- trim_info:

  list or NULL

- compliance_threshold:

  numeric or NULL

- source_call:

  call or NULL

- compliance_visits:

  visits used for patient-level adherence, or NULL

## Value

An \`mlpscore_result\` object
