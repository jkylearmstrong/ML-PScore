# Create or retrieve a variable map for the pipeline

This function creates a list mapping standardized pipeline concepts
(e.g. `"treatment"`, `"outcome"`) to the specific column names present
in your dataset.

## Usage

``` r
default_var_map(
  id = "PatientID",
  adherence = "Adherence",
  treatment = "Treatment",
  outcome = "Outcome",
  visit = "VisitNumber",
  compliant = "Compliant",
  matching_features = c("Age", "GenderRef", "DiseaseSeverity", "ComorbidityIndex"),
  repeated_features = c("ConcurrentMedication", "SymptomScore")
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

A named list containing the variable mappings required by core
functions.

## Details

**Note on defaults:** The default `matching_features` and
`repeated_features` are common clinical trial covariate names. When
applying this package to an *external* dataset you should almost always
supply your own covariate lists explicitly, or use
[`empty_var_map`](https://jkylearmstrong.github.io/ML-PScore/reference/empty_var_map.md)
and fill in only the columns that exist in your data. Absent columns are
silently dropped at modelling time, which can lead to under-adjustment
without a visible error.

## See also

[`empty_var_map`](https://jkylearmstrong.github.io/ML-PScore/reference/empty_var_map.md)
for an empty-features variant suited to external datasets.
