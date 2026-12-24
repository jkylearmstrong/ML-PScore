# Vignette 3: Automated Analysis Wrapper

## Objective

This vignette evaluates propensity score models and treatment effects
using the default synthetic dataset `adherence_trial` shipped with the
`MLPScore` package. The dataset contains 750 patient-visit records from
a simulated medication adherence trial, generated with
[`pslongSim`](https://github.com/jkylearmstrong/pslongSim); it holds no
patient data. We demonstrate the automated real data wrapper
[`run_real_data_analysis()`](https://jkylearmstrong.github.io/ML-PScore/reference/run_real_data_analysis.md)
and customize the pipeline to explore calibration, diagnostics, and
outcome summaries.

------------------------------------------------------------------------

## 1. Automated Analysis Wrapper

The function
[`run_real_data_analysis()`](https://jkylearmstrong.github.io/ML-PScore/reference/run_real_data_analysis.md)
automates the full biostatistical evaluation (estimation, weighting,
extraction, and comparison) at both the **observation** and **patient**
levels using the `adherence_trial` dataset by default.

``` r

library(MLPScore)
library(dplyr)
library(knitr)
library(ggplot2)

# Run default analysis
pipeline_res <- run_real_data_analysis(
  compliance_threshold = 0.80,
  ps_target = "compliance",
  seed = 12345
)

# Structure of results
names(pipeline_res)
#> [1] "results_obs"     "results_pt"      "diagnostics_obs" "diagnostics_pt"
```

------------------------------------------------------------------------

## 2. Treatment Effect Estimates

The outcome estimates for both the observation-level and patient-level
models are shown below:

### Observation-level Models

These models estimate the treatment effect clustering on patient ID to
account for repeated visits.

``` r

pipeline_res$results_obs %>%
  select(Level, Method, Term, Estimate, StdError, Statistic, StatName, observed_adherence_rate) %>%
  mutate(across(where(is.numeric), ~ round(., 4))) %>%
  kable()
```

| Level | Method | Term | Estimate | StdError | Statistic | StatName | observed_adherence_rate |
|:---|:---|:---|---:|---:|---:|:---|---:|
| obs | ITT | I | 0.8432 | 0.1614 | 5.2253 | t-value | 0.7170 |
| obs | Naive_unweighted | I | 0.6195 | 0.2070 | 2.9923 | t-value | 0.9202 |
| obs | PS_glm | I | 0.8918 | 0.2867 | 3.1107 | t-value | 0.9183 |
| obs | PS_baseline | I | 0.8912 | 0.2816 | 3.1648 | t-value | 0.9196 |
| obs | PS_gbm | I | 0.6871 | 0.2123 | 3.2370 | t-value | 0.9211 |
| obs | PS_xgb | I | 0.7758 | 0.2203 | 3.5220 | t-value | 0.9198 |
| obs | PS_rf | I | 0.5060 | 0.4161 | 1.2162 | t-value | 0.9093 |
| obs | PS_twang | I | 0.8918 | 0.2867 | 3.1107 | t-value | 0.9183 |
| obs | PS_adj | I | 1.9322 | 0.6448 | 2.9965 | t-value | 0.9202 |
| obs | PS_adj_glm | I | 1.9322 | 0.6448 | 2.9965 | t-value | 0.9202 |
| obs | PS_adj_baseline | I | 1.7396 | 0.6832 | 2.5462 | t-value | 0.9202 |
| obs | PS_adj_gbm | I | 0.6828 | 0.1919 | 3.5573 | t-value | 0.9202 |
| obs | PS_adj_xgb | I | 0.8255 | 0.2182 | 3.7823 | t-value | 0.9202 |
| obs | PS_adj_rf | I | 0.7706 | 0.2071 | 3.7205 | t-value | 0.9202 |
| obs | PS_adj_twang | I | 1.9322 | 0.6448 | 2.9965 | t-value | 0.9202 |

### Patient-level Models

These models estimate the treatment effect based on aggregate patient
compliance.

``` r

pipeline_res$results_pt %>%
  select(Level, Method, Term, Estimate, StdError, Statistic, StatName, observed_adherence_rate) %>%
  mutate(across(where(is.numeric), ~ round(., 4))) %>%
  kable()
```

| Level | Method | Term | Estimate | StdError | Statistic | StatName | observed_adherence_rate |
|:---|:---|:---|---:|---:|---:|:---|---:|
| pt | ITT | I | 0.8432 | 0.1614 | 5.2253 | t-value | 0.7170 |
| pt | Naive_unweighted | I | 0.6676 | 0.2414 | 2.7656 | t-value | 0.9018 |
| pt | PS_glm | I | 0.9583 | 0.3131 | 3.0607 | t-value | 0.9030 |
| pt | PS_baseline | I | 0.9583 | 0.3131 | 3.0607 | t-value | 0.9030 |
| pt | PS_gbm | I | 0.6810 | 0.2441 | 2.7899 | t-value | 0.9023 |
| pt | PS_xgb | I | 0.7714 | 0.2449 | 3.1500 | t-value | 0.9035 |
| pt | PS_rf | I | 1.8789 | 0.3157 | 5.9521 | t-value | 0.9061 |
| pt | PS_twang | I | 0.9583 | 0.3131 | 3.0607 | t-value | 0.9030 |
| pt | PS_adj | I | 0.7765 | 0.3463 | 2.2421 | t-value | 0.9018 |
| pt | PS_adj_glm | I | 0.7765 | 0.3463 | 2.2421 | t-value | 0.9018 |
| pt | PS_adj_baseline | I | 0.7765 | 0.3463 | 2.2421 | t-value | 0.9018 |
| pt | PS_adj_gbm | I | 0.7493 | 0.2188 | 3.4242 | t-value | 0.9018 |
| pt | PS_adj_xgb | I | 0.7493 | 0.2369 | 3.1626 | t-value | 0.9018 |
| pt | PS_adj_rf | I | 0.7653 | 0.2441 | 3.1358 | t-value | 0.9018 |
| pt | PS_adj_twang | I | 0.7765 | 0.3463 | 2.2421 | t-value | 0.9018 |

------------------------------------------------------------------------

## 3. Customizing the Analysis Pipeline

We can also run the individual pipeline steps manually for
`adherence_trial` to visualize calibration and overlap.

``` r

# 1. Prepare data
data("adherence_trial", package = "MLPScore")

dat_sc <- adherence_trial %>%
  mutate(
    adherence_scaled = TakingAdherence / 100,
    Compliant = factor(as.integer(adherence_scaled >= 0.8), levels = c(0, 1))
  )

# Define variables matching run_real_data_analysis defaults
covars <- c("gender", "age", "YearsSinceDiagnosis", "SeverityScore", "FunctionScore")
v_map <- default_var_map(
  id = "id", visit = "visit_month", treatment = "Treatment_Arm",
  outcome = "Response", adherence = "adherence_scaled", matching_features = covars
)

# 2. Run propensity score models
weighted_data <- estimate_ps_and_weights(dat_sc, level = "obs", var_map = v_map, seed = 42)
```

### Overlap Check

Checking the positivity assumption by plotting the estimated propensity
score distributions:

``` r

diags <- calculate_ps_diagnostics(weighted_data, var_map = v_map)
plot_ps_diagnostics(diags, type = "overlap")
```

![](vignette-3-pipeline-wrapper_files/figure-html/plot-overlap-1.png)
