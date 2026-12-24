# Synthetic Two-Arm Adherence Trial (adherence_trial)

A simulated two-arm trial with two adherence measures, used as the
default input to
[`run_real_data_analysis`](https://jkylearmstrong.github.io/ML-PScore/reference/run_real_data_analysis.md).
The columns are rescaled pslongSim variables. The scales are arbitrary
and do not represent any disease, drug, or study.

## Usage

``` r
adherence_trial
```

## Format

A data frame with 750 rows (150 patients, 5 visits) and 11 variables:

- id:

  Integer, unique patient identifier.

- visit_month:

  Numeric, month of the visit (0, 3, 6, 9, or 12).

- Treatment_Arm:

  Character, C (Control) or I (Intervention).

- gender:

  Character, Male or Female.

- age:

  Integer, age in years at baseline.

- YearsSinceDiagnosis:

  Numeric, years since diagnosis at baseline.

- SeverityScore:

  Numeric, severity score; higher is worse.

- FunctionScore:

  Numeric, function score; higher is better.

- Response:

  Numeric, continuous outcome.

- TakingAdherence:

  Numeric, percentage of prescribed doses taken (0–100).

- TimingAdherence:

  Numeric, percentage of doses taken on time (0–100).

## Source

Simulated with pslongSim (<https://github.com/jkylearmstrong/pslongSim>)
by `data-raw/example_data.R`. Contains no patient data.
