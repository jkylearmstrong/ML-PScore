# MLPScore 0.9.18

First public release.

- Propensity score estimation with logistic regression, `gbm`, `xgboost`, random forests, and `twang`, with cross-fitting.
- Weighted, covariate-adjusted, and AIPW outcome models for ITT and per-protocol populations, at patient or visit level.
- Balance, overlap, calibration, and weight diagnostics, plus a Shiny dashboard (`run_app()`).
- Three example datasets, `sim_data`, `adherence_trial`, and `corr_simulation`, all simulated with `pslongSim` by `data-raw/example_data.R`.
