# Changelog

## MLPScore 0.9.19

Results change in this version. Re-run analyses that used patient-level
weights, AIPW, or the diagnostics.

### Corrected estimates

- AIPW now stops with an error when the scores were estimated with
  `ps_target = "compliance"`. It previously treated the probability of
  adherence as the probability of treatment, which biased the estimate.
- With `ps_target = "treatment"`, scores are now the probability of the
  second level of the treatment factor. They previously followed
  alphabetical order, so AIPW used the wrong arm’s probability when the
  factor levels were in another order, such as `c("Placebo", "Drug")`.
- Patient-level weights now define adherence the way the `PP_pt`
  population does: mean adherence at or above the threshold, leaving out
  the first visit. The new `compliance_visits` argument of
  [`estimate_ps_and_weights()`](https://jkylearmstrong.github.io/ML-PScore/reference/estimate_ps_and_weights.md)
  sets other visits.
- [`run_real_data_analysis()`](https://jkylearmstrong.github.io/ML-PScore/reference/run_real_data_analysis.md)
  counts adherence exactly at the threshold as adherent, as the
  per-protocol populations do.
- [`run_per_protocol_analysis()`](https://jkylearmstrong.github.io/ML-PScore/reference/run_per_protocol_analysis.md)
  p-values for ITT and AIPW use the size of the full cohort for their
  degrees of freedom.

### Corrected diagnostics

- With `level = "pt"`, the returned `Compliant` column is the
  patient-level indicator that the scores model. Balance, overlap, and
  calibration previously compared patient-level scores with visit-level
  adherence.
- Calibration and overlap compare treatment scores with treatment, not
  with adherence.
- Balance tables and love plots show covariate names instead of row
  numbers.
- Balance for covariates with three or more categories includes the
  first category, and rows with a missing covariate no longer distort
  the weighted means.

### Other changes

- [`get_comparison_populations()`](https://jkylearmstrong.github.io/ML-PScore/reference/get_comparison_populations.md)
  warns when the weights and the per-protocol population disagree on who
  is adherent.
- [`estimate_ps_and_weights()`](https://jkylearmstrong.github.io/ML-PScore/reference/estimate_ps_and_weights.md)
  warns when scores could not be estimated and the overall mean is used,
  and can be run on data it has already scored.
- AIPW rows in
  [`summarize_comparisons()`](https://jkylearmstrong.github.io/ML-PScore/reference/summarize_comparisons.md)
  are labelled as the intent-to-treat cohort, which is what they
  estimate.
- The Shiny app applies the chosen adherence threshold to the weights
  and populations, and shows the unweighted per-protocol estimate.
- Dropped unused imports: forcats, parallelly, progressr, readr, and
  stringr.

## MLPScore 0.9.18

First public release.

- Propensity score estimation with logistic regression, `gbm`,
  `xgboost`, random forests, and `twang`, with cross-fitting.
- Weighted, covariate-adjusted, and AIPW outcome models for ITT and
  per-protocol populations, at patient or visit level.
- Balance, overlap, calibration, and weight diagnostics, plus a Shiny
  dashboard
  ([`run_app()`](https://jkylearmstrong.github.io/ML-PScore/reference/run_app.md)).
- Three example datasets, `sim_data`, `adherence_trial`, and
  `corr_simulation`, all simulated with `pslongSim` by
  `data-raw/example_data.R`.
