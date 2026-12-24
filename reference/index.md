# Package index

## Propensity Score Estimation and Weighting

Functions to fit propensity score models and estimate stabilized and
trimmed weights.

- [`ps_control()`](https://jkylearmstrong.github.io/ML-PScore/reference/ps_control.md)
  : Propensity-score control settings
- [`estimate_ps_and_weights()`](https://jkylearmstrong.github.io/ML-PScore/reference/estimate_ps_and_weights.md)
  : Fit PS models and calculate weights
- [`fit_ps_models_crossfit()`](https://jkylearmstrong.github.io/ML-PScore/reference/fit_ps_models_crossfit.md)
  : Fits GLM, Baseline GLM, GBM, XGBoost, Random Forest, and TWANG
  models across cross-fitting folds to estimate propensity scores.
- [`compute_stabilized_weights()`](https://jkylearmstrong.github.io/ML-PScore/reference/compute_stabilized_weights.md)
  : Compute stabilized or unstabilized weights from propensity scores
- [`trim_weights()`](https://jkylearmstrong.github.io/ML-PScore/reference/trim_weights.md)
  : Apply Weight Trimming

## Outcome Modeling and Estimation

Functions to subset populations, fit outcome models, and estimate
effects.

- [`get_comparison_populations()`](https://jkylearmstrong.github.io/ML-PScore/reference/get_comparison_populations.md)
  : Extract Comparison Populations for Analysis
- [`fit_outcome_model()`](https://jkylearmstrong.github.io/ML-PScore/reference/fit_outcome_model.md)
  : Fit Outcome Model
- [`summarize_comparisons()`](https://jkylearmstrong.github.io/ML-PScore/reference/summarize_comparisons.md)
  : Extract Treatment Effect Estimates and Compare Methods
- [`fit_ps_covariate_adjustment()`](https://jkylearmstrong.github.io/ML-PScore/reference/fit_ps_covariate_adjustment.md)
  : Regression Adjustment with Propensity Score as Covariate
- [`run_per_protocol_analysis()`](https://jkylearmstrong.github.io/ML-PScore/reference/run_per_protocol_analysis.md)
  : Run Per-Protocol Analysis at Multiple Adherence Cutoffs
- [`fit_aipw()`](https://jkylearmstrong.github.io/ML-PScore/reference/fit_aipw.md)
  : Augmented Inverse Probability Weighting Estimator
- [`infer_outcome_type()`](https://jkylearmstrong.github.io/ML-PScore/reference/infer_outcome_type.md)
  : Infer Outcome Type (Binary or Continuous)

## Diagnostics and Positivity Checks

Functions for assessing positivity, propensity score distribution, and
model calibration.

- [`calculate_ps_diagnostics()`](https://jkylearmstrong.github.io/ML-PScore/reference/calculate_ps_diagnostics.md)
  : Calculate PS diagnostics (SMD, ESS, Overlap)
- [`check_positivity()`](https://jkylearmstrong.github.io/ML-PScore/reference/check_positivity.md)
  : Check positivity violations in propensity scores
- [`get_calibration_data()`](https://jkylearmstrong.github.io/ML-PScore/reference/get_calibration_data.md)
  : Generate calibration data for PS models
- [`get_calibration_data_multi()`](https://jkylearmstrong.github.io/ML-PScore/reference/get_calibration_data_multi.md)
  : Generate calibration data for multiple PS methods
- [`diagnose_weights()`](https://jkylearmstrong.github.io/ML-PScore/reference/diagnose_weights.md)
  : Comprehensive Weight Diagnostics
- [`validate_weights()`](https://jkylearmstrong.github.io/ML-PScore/reference/validate_weights.md)
  : Validate Weight Vector Safety
- [`weighted_variance()`](https://jkylearmstrong.github.io/ML-PScore/reference/weighted_variance.md)
  : Weighted Variance (Lumley 2004)

## Parameter Management

Functions for reading, validating, and managing simulation parameters
and settings.

- [`default_var_map()`](https://jkylearmstrong.github.io/ML-PScore/reference/default_var_map.md)
  : Create or retrieve a variable map for the pipeline
- [`empty_var_map()`](https://jkylearmstrong.github.io/ML-PScore/reference/empty_var_map.md)
  : Create an empty-features variable map for external datasets
- [`validate_var_map()`](https://jkylearmstrong.github.io/ML-PScore/reference/validate_var_map.md)
  : Validate a variable map structure
- [`generate_params_grid()`](https://jkylearmstrong.github.io/ML-PScore/reference/generate_params_grid.md)
  : Programmatically generate parameter grid
- [`get_scenario_params()`](https://jkylearmstrong.github.io/ML-PScore/reference/get_scenario_params.md)
  : Get Parameter List for a Specific Scenario
- [`verify_rho_uv()`](https://jkylearmstrong.github.io/ML-PScore/reference/verify_rho_uv.md)
  : Verify realized correlation between adherence and outcome random
  effects
- [`estimand_choice()`](https://jkylearmstrong.github.io/ML-PScore/reference/estimand_choice.md)
  : Estimand Choice Helper

## S3 Constructors and Methods

Structured result objects and broom-compatible methods.

- [`new_mlpscore_result()`](https://jkylearmstrong.github.io/ML-PScore/reference/new_mlpscore_result.md)
  : Construct an mlpscore_result Object
- [`new_mlpscore_summary()`](https://jkylearmstrong.github.io/ML-PScore/reference/new_mlpscore_summary.md)
  : Construct an mlpscore_summary Object

## Real Data Analysis

Functions for executing the ML-PScore analysis workflow on trial data.

- [`run_real_data_analysis()`](https://jkylearmstrong.github.io/ML-PScore/reference/run_real_data_analysis.md)
  : Run Propensity Score Analysis on Real/Synthetic Clinical Trial Data
- [`run_app()`](https://jkylearmstrong.github.io/ML-PScore/reference/run_app.md)
  : Run Interactive Shiny Dashboard

## Visualization

Functions for plotting propensity score overlap, diagnostics,
calibration, and bias sweeps.

- [`plot_bias_sweep()`](https://jkylearmstrong.github.io/ML-PScore/reference/plot_bias_sweep.md)
  : Plot Bias Across Scenarios (Generic for Fig 4, 5, 6, 7)
- [`plot_bias_vs_adherence_obs()`](https://jkylearmstrong.github.io/ML-PScore/reference/plot_bias_vs_adherence_obs.md)
  : Plot Bias vs Observed Adherence Rate at Observation Level
- [`plot_bias_vs_adherence_pt()`](https://jkylearmstrong.github.io/ML-PScore/reference/plot_bias_vs_adherence_pt.md)
  : Plot Bias vs Observed Adherence Rate at Patient Level
- [`plot_bias_vs_confounding_obs()`](https://jkylearmstrong.github.io/ML-PScore/reference/plot_bias_vs_confounding_obs.md)
  : Plot Bias vs Confounding Strength at Observation Level
- [`plot_bias_vs_confounding_pt()`](https://jkylearmstrong.github.io/ML-PScore/reference/plot_bias_vs_confounding_pt.md)
  : Plot Bias vs Confounding Strength at Patient Level
- [`plot_calibration()`](https://jkylearmstrong.github.io/ML-PScore/reference/plot_calibration.md)
  : Plot PS model calibration
- [`plot_calibration_multi()`](https://jkylearmstrong.github.io/ML-PScore/reference/plot_calibration_multi.md)
  : Generate calibration curves for multiple methods
- [`plot_estimates_helper()`](https://jkylearmstrong.github.io/ML-PScore/reference/plot_estimates_helper.md)
  : Plot Estimates Helper
- [`plot_itt_vs_ps_pt()`](https://jkylearmstrong.github.io/ML-PScore/reference/plot_itt_vs_ps_pt.md)
  : Plot ITT vs. PS Estimators at Patient Level
- [`plot_love()`](https://jkylearmstrong.github.io/ML-PScore/reference/plot_love.md)
  : Create Love Plot for SMD Comparison
- [`plot_overlap()`](https://jkylearmstrong.github.io/ML-PScore/reference/plot_overlap.md)
  : Plot PS Distribution Overlap by Treatment/Compliance Group
- [`plot_pp_vs_ps_obs()`](https://jkylearmstrong.github.io/ML-PScore/reference/plot_pp_vs_ps_obs.md)
  : Plot PP vs. PS Estimators at Observation Level
- [`plot_pp_vs_ps_pt()`](https://jkylearmstrong.github.io/ML-PScore/reference/plot_pp_vs_ps_pt.md)
  : Plot PP vs. PS Estimators at Patient Level
- [`plot_ps_diagnostics()`](https://jkylearmstrong.github.io/ML-PScore/reference/plot_ps_diagnostics.md)
  : Plot PS Diagnostics (Love plot, Overlap, ESS)
- [`plot(`*`<mlpscore_calibration>`*`)`](https://jkylearmstrong.github.io/ML-PScore/reference/plot.mlpscore_calibration.md)
  : Plot method for mlpscore_calibration
- [`plot(`*`<mlpscore_calibration_multi>`*`)`](https://jkylearmstrong.github.io/ML-PScore/reference/plot.mlpscore_calibration_multi.md)
  : Plot method for mlpscore_calibration_multi
- [`plot(`*`<mlpscore_diagnostics>`*`)`](https://jkylearmstrong.github.io/ML-PScore/reference/plot.mlpscore_diagnostics.md)
  : Plot method for mlpscore_diagnostics
- [`plot(`*`<mlpscore_result>`*`)`](https://jkylearmstrong.github.io/ML-PScore/reference/plot.mlpscore_result.md)
  : Plot method for mlpscore_result
- [`plot(`*`<mlpscore_sweep>`*`)`](https://jkylearmstrong.github.io/ML-PScore/reference/plot.mlpscore_sweep.md)
  : Plot method for mlpscore_sweep
- [`export_figures()`](https://jkylearmstrong.github.io/ML-PScore/reference/export_figures.md)
  : Export figures to a directory
- [`make_all_figures()`](https://jkylearmstrong.github.io/ML-PScore/reference/make_all_figures.md)
  : Make All Figures (1 through 7)
- [`okabe_ito_palette`](https://jkylearmstrong.github.io/ML-PScore/reference/okabe_ito_palette.md)
  : Okabe-Ito Colorblind-Safe Palette Values
- [`scale_color_okabe_ito()`](https://jkylearmstrong.github.io/ML-PScore/reference/scale_color_okabe_ito.md)
  : Okabe-Ito Colorblind-Safe Color Scale
- [`scale_fill_okabe_ito()`](https://jkylearmstrong.github.io/ML-PScore/reference/scale_fill_okabe_ito.md)
  : Okabe-Ito Colorblind-Safe Fill Scale

## Datasets

Simulated example datasets, generated with pslongSim.

- [`adherence_trial`](https://jkylearmstrong.github.io/ML-PScore/reference/adherence_trial.md)
  : Synthetic Two-Arm Adherence Trial (adherence_trial)
- [`corr_simulation`](https://jkylearmstrong.github.io/ML-PScore/reference/corr_simulation.md)
  : Simulated Trials at Increasing Confounding (corr_simulation)
- [`sim_data`](https://jkylearmstrong.github.io/ML-PScore/reference/sim_data.md)
  : Simulated Three-Arm Longitudinal Trial (sim_data)
