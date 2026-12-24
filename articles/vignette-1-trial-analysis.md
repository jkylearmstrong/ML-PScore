# Vignette 1: Trial Analysis Across Outcomes and Adherence Measures

## Introduction

This vignette analyzes one trial several ways, changing which variable
is the outcome and which one defines adherence. It uses
`adherence_trial`, a synthetic two-arm trial of 150 patients seen at
months 0, 3, 6, 9, and 12. The data were simulated with
[`pslongSim`](https://github.com/jkylearmstrong/pslongSim) and contain
no patient records, so the estimates illustrate the workflow and are not
clinical findings.

------------------------------------------------------------------------

## 1. Prepare the Data

``` r

library(MLPScore)
library(dplyr)
library(knitr)
library(ggplot2)

data("adherence_trial", package = "MLPScore")

covars <- c("age", "gender", "YearsSinceDiagnosis", "SeverityScore", "FunctionScore")

trial <- adherence_trial %>%
  mutate(
    Treatment_Arm = as.factor(Treatment_Arm),
    gender = as.factor(gender)
  )

cat(sprintf("%d patients, %d visits\n", n_distinct(trial$id), nrow(trial)))
#> 150 patients, 750 visits
```

------------------------------------------------------------------------

## 2. Run Four Scenarios

We define compliance as at least 80% adherence and analyze four
scenarios:

1.  **Scenario 1**: Outcome = `TakingAdherence` \| Adherence =
    `TakingAdherence`
2.  **Scenario 2**: Outcome = `TimingAdherence` \| Adherence =
    `TimingAdherence`
3.  **Scenario 3**: Outcome = `Response` \| Adherence =
    `TakingAdherence`
4.  **Scenario 4**: Outcome = `Response` \| Adherence =
    `TimingAdherence`

``` r

scenarios <- list(
  list(num = 1, outcome = "TakingAdherence", adherence = "TakingAdherence"),
  list(num = 2, outcome = "TimingAdherence", adherence = "TimingAdherence"),
  list(num = 3, outcome = "Response", adherence = "TakingAdherence"),
  list(num = 4, outcome = "Response", adherence = "TimingAdherence")
)

all_results <- list()

for (sc in scenarios) {
  dat_sc <- trial %>%
    mutate(
      adherence_scaled = !!sym(sc$adherence) / 100,
      Compliant = factor(as.integer(adherence_scaled >= 0.8), levels = c(0, 1))
    )
  
  v_map <- default_var_map(
    id = "id",
    visit = "visit_month",
    treatment = "Treatment_Arm",
    outcome = sc$outcome,
    adherence = "adherence_scaled",
    matching_features = covars
  )
  
  sc_res_list <- list()
  for (lvl in c("obs", "pt")) {
    # Suppress warnings for stochastic convergence limits inside minimal test modes
    suppressWarnings({
      weighted_data <- estimate_ps_and_weights(dat_sc, level = lvl, var_map = v_map, seed = 42)
      pops <- get_comparison_populations(weighted_data, var_map = v_map)
      results <- summarize_comparisons(weighted_data, pops, level = lvl, var_map = v_map, include_interaction = FALSE)
      sc_res_list[[lvl]] <- results
    })
  }
  
  all_results[[sc$num]] <- bind_rows(sc_res_list) %>% mutate(Scenario = sc$num)
}
```

### Scenario Results Table

Below are the treatment effect estimates across scenarios 1 and 3:

#### Scenario 1: Adherence Outcome

``` r

all_results[[1]] %>%
  select(Level, Method, Term, Estimate, StdError, Statistic, StatName, observed_adherence_rate) %>%
  mutate(across(where(is.numeric), ~ round(., 4))) %>%
  kable()
```

| Level | Method | Term | Estimate | StdError | Statistic | StatName | observed_adherence_rate |
|:---|:---|:---|---:|---:|---:|:---|---:|
| obs | ITT | I | 12.3088 | 3.2157 | 3.8277 | t-value | 0.7170 |
| obs | Naive_unweighted | I | 1.5930 | 0.9630 | 1.6542 | t-value | 0.9202 |
| obs | PS_glm | I | 1.8030 | 0.7998 | 2.2545 | t-value | 0.9192 |
| obs | PS_baseline | I | 1.7036 | 0.8005 | 2.1281 | t-value | 0.9204 |
| obs | PS_gbm | I | 1.5356 | 0.8752 | 1.7546 | t-value | 0.9213 |
| obs | PS_xgb | I | 1.9606 | 0.9775 | 2.0058 | t-value | 0.9183 |
| obs | PS_rf | I | 3.6855 | 1.6195 | 2.2757 | t-value | 0.9135 |
| obs | PS_twang | I | 1.8030 | 0.7998 | 2.2545 | t-value | 0.9192 |
| obs | PS_adj | I | 7.3760 | 2.5938 | 2.8437 | t-value | 0.9202 |
| obs | PS_adj_glm | I | 7.3760 | 2.5938 | 2.8437 | t-value | 0.9202 |
| obs | PS_adj_baseline | I | 7.5332 | 2.7434 | 2.7459 | t-value | 0.9202 |
| obs | PS_adj_gbm | I | 1.5439 | 0.9974 | 1.5479 | t-value | 0.9202 |
| obs | PS_adj_xgb | I | 1.1799 | 1.0532 | 1.1203 | t-value | 0.9202 |
| obs | PS_adj_rf | I | 1.0979 | 1.0594 | 1.0363 | t-value | 0.9202 |
| obs | PS_adj_twang | I | 7.3760 | 2.5938 | 2.8437 | t-value | 0.9202 |
| pt | ITT | I | 12.3088 | 3.2157 | 3.8277 | t-value | 0.7170 |
| pt | Naive_unweighted | I | 3.0850 | 1.4021 | 2.2003 | t-value | 0.9018 |
| pt | PS_glm | I | 2.9209 | 1.3299 | 2.1963 | t-value | 0.9005 |
| pt | PS_baseline | I | 2.9209 | 1.3299 | 2.1963 | t-value | 0.9005 |
| pt | PS_gbm | I | 3.0342 | 1.4434 | 2.1021 | t-value | 0.9017 |
| pt | PS_xgb | I | 3.0446 | 1.3968 | 2.1797 | t-value | 0.9034 |
| pt | PS_rf | I | 5.4632 | 1.7341 | 3.1504 | t-value | 0.9198 |
| pt | PS_twang | I | 2.9209 | 1.3299 | 2.1963 | t-value | 0.9005 |
| pt | PS_adj | I | 1.5601 | 2.6122 | 0.5972 | t-value | 0.9018 |
| pt | PS_adj_glm | I | 1.5601 | 2.6122 | 0.5972 | t-value | 0.9018 |
| pt | PS_adj_baseline | I | 1.5601 | 2.6122 | 0.5972 | t-value | 0.9018 |
| pt | PS_adj_gbm | I | 3.0401 | 1.4918 | 2.0379 | t-value | 0.9018 |
| pt | PS_adj_xgb | I | 3.3849 | 1.5663 | 2.1610 | t-value | 0.9018 |
| pt | PS_adj_rf | I | 2.5886 | 1.5915 | 1.6265 | t-value | 0.9018 |
| pt | PS_adj_twang | I | 1.5601 | 2.6122 | 0.5972 | t-value | 0.9018 |

#### Scenario 3: Response Outcome (Taking Adherence Compliance)

``` r

all_results[[3]] %>%
  select(Level, Method, Term, Estimate, StdError, Statistic, StatName, observed_adherence_rate) %>%
  mutate(across(where(is.numeric), ~ round(., 4))) %>%
  kable()
```

| Level | Method | Term | Estimate | StdError | Statistic | StatName | observed_adherence_rate |
|:---|:---|:---|---:|---:|---:|:---|---:|
| obs | ITT | I | 0.8432 | 0.1614 | 5.2253 | t-value | 0.7170 |
| obs | Naive_unweighted | I | 0.6195 | 0.2070 | 2.9923 | t-value | 0.9202 |
| obs | PS_glm | I | 0.8983 | 0.2800 | 3.2079 | t-value | 0.9192 |
| obs | PS_baseline | I | 0.9008 | 0.2731 | 3.2992 | t-value | 0.9204 |
| obs | PS_gbm | I | 0.6791 | 0.2140 | 3.1727 | t-value | 0.9213 |
| obs | PS_xgb | I | 0.8593 | 0.2627 | 3.2711 | t-value | 0.9183 |
| obs | PS_rf | I | 0.9469 | 0.3313 | 2.8583 | t-value | 0.9135 |
| obs | PS_twang | I | 0.8983 | 0.2800 | 3.2079 | t-value | 0.9192 |
| obs | PS_adj | I | 0.8134 | 0.5270 | 1.5435 | t-value | 0.9202 |
| obs | PS_adj_glm | I | 0.8134 | 0.5270 | 1.5435 | t-value | 0.9202 |
| obs | PS_adj_baseline | I | 0.6775 | 0.5506 | 1.2304 | t-value | 0.9202 |
| obs | PS_adj_gbm | I | 0.6797 | 0.1929 | 3.5245 | t-value | 0.9202 |
| obs | PS_adj_xgb | I | 0.6537 | 0.2019 | 3.2381 | t-value | 0.9202 |
| obs | PS_adj_rf | I | 0.6633 | 0.2073 | 3.2004 | t-value | 0.9202 |
| obs | PS_adj_twang | I | 0.8134 | 0.5270 | 1.5435 | t-value | 0.9202 |
| pt | ITT | I | 0.8432 | 0.1614 | 5.2253 | t-value | 0.7170 |
| pt | Naive_unweighted | I | 0.6676 | 0.2414 | 2.7656 | t-value | 0.9018 |
| pt | PS_glm | I | 1.0598 | 0.3333 | 3.1794 | t-value | 0.9005 |
| pt | PS_baseline | I | 1.0598 | 0.3333 | 3.1794 | t-value | 0.9005 |
| pt | PS_gbm | I | 0.6666 | 0.2452 | 2.7185 | t-value | 0.9017 |
| pt | PS_xgb | I | 0.7670 | 0.2559 | 2.9969 | t-value | 0.9034 |
| pt | PS_rf | I | 0.6476 | 0.2662 | 2.4332 | t-value | 0.9198 |
| pt | PS_twang | I | 1.0598 | 0.3333 | 3.1794 | t-value | 0.9005 |
| pt | PS_adj | I | 0.7812 | 0.3873 | 2.0172 | t-value | 0.9018 |
| pt | PS_adj_glm | I | 0.7812 | 0.3873 | 2.0172 | t-value | 0.9018 |
| pt | PS_adj_baseline | I | 0.7812 | 0.3873 | 2.0172 | t-value | 0.9018 |
| pt | PS_adj_gbm | I | 0.7460 | 0.2229 | 3.3471 | t-value | 0.9018 |
| pt | PS_adj_xgb | I | 0.6981 | 0.2271 | 3.0738 | t-value | 0.9018 |
| pt | PS_adj_rf | I | 0.7114 | 0.2396 | 2.9689 | t-value | 0.9018 |
| pt | PS_adj_twang | I | 0.7812 | 0.3873 | 2.0172 | t-value | 0.9018 |

### Visualizing Overlap Density

Evaluating the propensity score distribution overlap for Scenario 3:

``` r

# Run diagnostics on Scenario 3 (obs level)
dat_sc3 <- trial %>%
  mutate(
    adherence_scaled = TakingAdherence / 100,
    Compliant = factor(as.integer(adherence_scaled >= 0.8), levels = c(0, 1))
  )
v_map_sc3 <- default_var_map(
  id = "id", visit = "visit_month", treatment = "Treatment_Arm",
  outcome = "Response", adherence = "adherence_scaled", matching_features = covars
)
suppressWarnings({
  weighted_sc3 <- estimate_ps_and_weights(dat_sc3, level = "obs", var_map = v_map_sc3, seed = 42)
})
diags_sc3 <- calculate_ps_diagnostics(weighted_sc3, var_map = v_map_sc3)

plot_ps_diagnostics(diags_sc3, type = "overlap")
```

![](vignette-1-trial-analysis_files/figure-html/plot-overlap-sc3-1.png)

### Covariate Balance

The Love plot shows the standardized mean difference of each covariate
before and after weighting:

``` r

plot_ps_diagnostics(diags_sc3, type = "love")
```

![](vignette-1-trial-analysis_files/figure-html/plot-balance-sc3-1.png)
