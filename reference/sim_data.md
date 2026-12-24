# Simulated Three-Arm Longitudinal Trial (sim_data)

A simulated trial with mean adherence of about 80%, used in the package
tutorial. Treatment does not affect adherence, so the true effects
relative to `Treatment_1` are 1 for `Treatment_2` and 2 for
`Treatment_3`.

## Usage

``` r
sim_data
```

## Format

A data frame with 900 rows (300 patients, 3 visits) and 11 variables:

- PatientID:

  Character, unique patient identifier (e.g., P0001).

- VisitNumber:

  Integer, visit number within the patient's trajectory.

- Treatment:

  Factor, randomized arm (`Treatment_1`, `Treatment_2`, or
  `Treatment_3`).

- Age:

  Integer, age in years at baseline.

- GenderMale:

  Integer, 1 = male, 0 = female.

- BaselineBiomarker:

  Numeric, `Biomarker` at the first visit.

- Biomarker:

  Numeric, time-varying AR(1) biomarker.

- SideEffect:

  Integer, 1 if a side effect occurred at the visit.

- Adherence:

  Numeric, adherence at the visit (0–1).

- Compliant:

  Factor, 1 if `Adherence` is at least 0.80, otherwise 0.

- Outcome:

  Numeric, continuous outcome.

## Source

Simulated with pslongSim (<https://github.com/jkylearmstrong/pslongSim>)
by `data-raw/example_data.R`. Contains no patient data.
