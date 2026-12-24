# Simulated Trials at Increasing Confounding (corr_simulation)

Five simulated two-arm trials that differ only in `r`, the correlation
between the unobserved subject effects on adherence and on the outcome.
Treatment lowers adherence, and adherence itself has no effect on the
outcome, so the true treatment effect is 0.5 at every `r`.

## Usage

``` r
corr_simulation
```

## Format

A data frame with 5,000 rows (200 patients, 5 visits, 5 values of `r`)
and 12 variables:

- r:

  Numeric, subject-effect correlation (0.1, 0.3, 0.5, 0.7, or 0.9).

- PatientID:

  Character, unique patient identifier (e.g., P0001).

- VisitNumber:

  Integer, visit number within the patient's trajectory.

- Treatment:

  Factor, randomized arm (`Treatment_1` is the reference).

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
