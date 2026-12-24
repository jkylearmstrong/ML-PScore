# Create an empty-features variable map for external datasets

A convenience wrapper around
[`default_var_map`](https://jkylearmstrong.github.io/ML-PScore/reference/default_var_map.md)
that sets `matching_features` and `repeated_features` to `character(0)`.
Use this as a starting point when working with an external dataset and
supply your own covariate names explicitly to avoid accidental
under-adjustment.

## Usage

``` r
empty_var_map(
  id = "PatientID",
  adherence = "Adherence",
  treatment = "Treatment",
  outcome = "Outcome",
  visit = "VisitNumber",
  compliant = "Compliant",
  matching_features = character(0),
  repeated_features = character(0)
)
```

## Arguments

- id:

  character, name of the patient identifier column.

- adherence:

  character, name of the adherence/compliance column (expected to be
  numeric 0-1, or binary factor).

- treatment:

  character, name of the treatment assignment column (expected to be a
  factor).

- outcome:

  character, name of the outcome column (expected to be numeric for
  continuous, or binary 0/1).

- visit:

  character, name of the visit/time indicator column.

- compliant:

  character, name of the compliance/completer indicator column.

- matching_features:

  character vector, names of baseline covariates (constant per patient)
  to use in propensity score models.

- repeated_features:

  character vector, names of time-varying covariates (can change per
  visit) to include in observation-level models.

## Value

A named list with the same structure as
[`default_var_map`](https://jkylearmstrong.github.io/ML-PScore/reference/default_var_map.md)
but with empty covariate vectors.

## See also

[`default_var_map`](https://jkylearmstrong.github.io/ML-PScore/reference/default_var_map.md)

## Examples

``` r
vm <- empty_var_map(
  id = "patient_id", adherence = "adh_rate", treatment = "arm",
  outcome = "egfr_change", visit = "month", compliant = "is_compliant",
  matching_features = c("age", "sex", "baseline_egfr"),
  repeated_features = c("concurrent_med")
)
```
