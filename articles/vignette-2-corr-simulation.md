# Vignette 2: Correlation Simulation Analysis

## Introduction

This vignette evaluates the treatment effect across different levels of
the correlation parameter $`r`$ using the `corr_simulation` dataset,
simulated with
[`pslongSim`](https://github.com/jkylearmstrong/pslongSim). The
parameter $`r`$ governs the correlation between the unobserved
subject-level effect on compliance and the unobserved subject-level
effect on outcome (representing confounding strength). Treatment lowers
adherence, but adherence has no effect on the outcome, so the true
treatment effect is 0.5 at every $`r`$. The intent-to-treat estimate
should therefore sit near 0.5, while estimates in adherence-defined
subsets can drift because treatment affects who enters the subset. There
is only one simulated trial per $`r`$, so part of any difference is
sampling noise.

The propensity models use: - baseline covariates: `Age`, `GenderMale`,
`BaselineBiomarker` - time-varying covariates: `SideEffect`, `Biomarker`

------------------------------------------------------------------------

## 1. Load and Prepare the Dataset

``` r

library(MLPScore)
library(dplyr)
library(knitr)
library(ggplot2)

# Load package dataset
data("corr_simulation", package = "MLPScore")

baseline_covars <- c("Age", "GenderMale", "BaselineBiomarker")
visit_covars <- c("SideEffect", "Biomarker")

r_vals <- sort(unique(corr_simulation$r))
cat(sprintf("Analyzed %d rows across r values: %s\n", nrow(corr_simulation), paste(r_vals, collapse = ", ")))
#> Analyzed 5000 rows across r values: 0.1, 0.3, 0.5, 0.7, 0.9
```

------------------------------------------------------------------------

## 2. Execute Propensity Analysis Across Correlation values

We run the propensity score models at both observation (`obs`) and
patient (`pt`) levels for each correlation parameter $`r`$:

``` r

all_r_results <- list()

for (r_val in r_vals) {
  dat_r <- corr_simulation %>% filter(abs(r - r_val) < 1e-5)
  
  v_map <- default_var_map(
    matching_features = baseline_covars,
    repeated_features = visit_covars
  )
  
  r_res_list <- list()
  for (lvl in c("obs", "pt")) {
    # Run estimation
    weighted_data <- estimate_ps_and_weights(dat_r, level = lvl, var_map = v_map, seed = 42)
    pops <- get_comparison_populations(weighted_data, var_map = v_map)
    results <- summarize_comparisons(weighted_data, pops, level = lvl, var_map = v_map, include_interaction = FALSE)
    r_res_list[[lvl]] <- results
  }
  
  all_r_results[[as.character(r_val)]] <- bind_rows(r_res_list) %>% mutate(r = r_val)
}

combined_results <- bind_rows(all_r_results)
```

------------------------------------------------------------------------

## 3. Results Summary Table

The table below summarizes the treatment effect estimates for each
correlation level:

``` r

combined_results %>%
  select(r, Level, Method, Term, Estimate, StdError, Statistic, StatName, observed_adherence_rate) %>%
  mutate(across(where(is.numeric), ~ round(., 4))) %>%
  kable()
```

| r | Level | Method | Term | Estimate | StdError | Statistic | StatName | observed_adherence_rate |
|---:|:---|:---|:---|---:|---:|---:|:---|---:|
| 0.1 | obs | ITT | Treatment_2 | 0.5062 | 0.1323 | 3.8268 | t-value | 0.7090 |
| 0.1 | obs | Naive_unweighted | Treatment_2 | 0.8769 | 0.1921 | 4.5640 | t-value | 0.9201 |
| 0.1 | obs | PS_glm | Treatment_2 | 0.6882 | 0.2069 | 3.3257 | t-value | 0.9122 |
| 0.1 | obs | PS_baseline | Treatment_2 | 0.7934 | 0.1931 | 4.1093 | t-value | 0.9141 |
| 0.1 | obs | PS_gbm | Treatment_2 | 0.8896 | 0.1925 | 4.6205 | t-value | 0.9206 |
| 0.1 | obs | PS_xgb | Treatment_2 | 0.8482 | 0.1915 | 4.4304 | t-value | 0.9196 |
| 0.1 | obs | PS_rf | Treatment_2 | 1.3247 | 0.3886 | 3.4089 | t-value | 0.8989 |
| 0.1 | obs | PS_twang | Treatment_2 | 0.6882 | 0.2069 | 3.3257 | t-value | 0.9122 |
| 0.1 | obs | PS_adj | Treatment_2 | -0.3484 | 0.5912 | -0.5893 | t-value | 0.9201 |
| 0.1 | obs | PS_adj_glm | Treatment_2 | -0.3484 | 0.5912 | -0.5893 | t-value | 0.9201 |
| 0.1 | obs | PS_adj_baseline | Treatment_2 | -0.0704 | 0.7390 | -0.0953 | t-value | 0.9201 |
| 0.1 | obs | PS_adj_gbm | Treatment_2 | 0.9177 | 0.1816 | 5.0540 | t-value | 0.9201 |
| 0.1 | obs | PS_adj_xgb | Treatment_2 | 0.9299 | 0.1978 | 4.7006 | t-value | 0.9201 |
| 0.1 | obs | PS_adj_rf | Treatment_2 | 0.8066 | 0.1960 | 4.1153 | t-value | 0.9201 |
| 0.1 | obs | PS_adj_twang | Treatment_2 | -0.3484 | 0.5912 | -0.5893 | t-value | 0.9201 |
| 0.1 | pt | ITT | Treatment_2 | 0.5062 | 0.1323 | 3.8268 | t-value | 0.7090 |
| 0.1 | pt | Naive_unweighted | Treatment_2 | 0.8309 | 0.2129 | 3.9031 | t-value | 0.9128 |
| 0.1 | pt | PS_glm | Treatment_2 | 0.6836 | 0.2064 | 3.3122 | t-value | 0.9041 |
| 0.1 | pt | PS_baseline | Treatment_2 | 0.6836 | 0.2064 | 3.3122 | t-value | 0.9041 |
| 0.1 | pt | PS_gbm | Treatment_2 | 0.8195 | 0.2067 | 3.9649 | t-value | 0.9124 |
| 0.1 | pt | PS_xgb | Treatment_2 | 0.8738 | 0.2101 | 4.1594 | t-value | 0.9107 |
| 0.1 | pt | PS_rf | Treatment_2 | 0.9551 | 0.4959 | 1.9258 | t-value | 0.8776 |
| 0.1 | pt | PS_twang | Treatment_2 | 0.6836 | 0.2064 | 3.3122 | t-value | 0.9041 |
| 0.1 | pt | PS_adj | Treatment_2 | -0.1823 | 0.7063 | -0.2581 | t-value | 0.9128 |
| 0.1 | pt | PS_adj_glm | Treatment_2 | -0.1823 | 0.7063 | -0.2581 | t-value | 0.9128 |
| 0.1 | pt | PS_adj_baseline | Treatment_2 | -0.1823 | 0.7063 | -0.2581 | t-value | 0.9128 |
| 0.1 | pt | PS_adj_gbm | Treatment_2 | 0.8353 | 0.2015 | 4.1450 | t-value | 0.9128 |
| 0.1 | pt | PS_adj_xgb | Treatment_2 | 0.8381 | 0.2304 | 3.6381 | t-value | 0.9128 |
| 0.1 | pt | PS_adj_rf | Treatment_2 | 0.8861 | 0.2099 | 4.2213 | t-value | 0.9128 |
| 0.1 | pt | PS_adj_twang | Treatment_2 | -0.1823 | 0.7063 | -0.2581 | t-value | 0.9128 |
| 0.3 | obs | ITT | Treatment_2 | 0.5489 | 0.1241 | 4.4235 | t-value | 0.6962 |
| 0.3 | obs | Naive_unweighted | Treatment_2 | 0.6492 | 0.1977 | 3.2846 | t-value | 0.9243 |
| 0.3 | obs | PS_glm | Treatment_2 | 0.5914 | 0.2030 | 2.9128 | t-value | 0.9152 |
| 0.3 | obs | PS_baseline | Treatment_2 | 0.6169 | 0.2056 | 3.0012 | t-value | 0.9182 |
| 0.3 | obs | PS_gbm | Treatment_2 | 0.6735 | 0.2111 | 3.1911 | t-value | 0.9247 |
| 0.3 | obs | PS_xgb | Treatment_2 | 0.5261 | 0.2354 | 2.2351 | t-value | 0.9211 |
| 0.3 | obs | PS_rf | Treatment_2 | 0.6522 | 0.4697 | 1.3886 | t-value | 0.8996 |
| 0.3 | obs | PS_twang | Treatment_2 | 0.5914 | 0.2030 | 2.9128 | t-value | 0.9152 |
| 0.3 | obs | PS_adj | Treatment_2 | 0.2466 | 0.5922 | 0.4163 | t-value | 0.9243 |
| 0.3 | obs | PS_adj_glm | Treatment_2 | 0.2466 | 0.5922 | 0.4163 | t-value | 0.9243 |
| 0.3 | obs | PS_adj_baseline | Treatment_2 | 0.4170 | 0.8632 | 0.4831 | t-value | 0.9243 |
| 0.3 | obs | PS_adj_gbm | Treatment_2 | 0.7256 | 0.1922 | 3.7750 | t-value | 0.9243 |
| 0.3 | obs | PS_adj_xgb | Treatment_2 | 0.7628 | 0.2225 | 3.4281 | t-value | 0.9243 |
| 0.3 | obs | PS_adj_rf | Treatment_2 | 0.7375 | 0.2144 | 3.4396 | t-value | 0.9243 |
| 0.3 | obs | PS_adj_twang | Treatment_2 | 0.2466 | 0.5922 | 0.4163 | t-value | 0.9243 |
| 0.3 | pt | ITT | Treatment_2 | 0.5489 | 0.1241 | 4.4235 | t-value | 0.6962 |
| 0.3 | pt | Naive_unweighted | Treatment_2 | 0.5770 | 0.2171 | 2.6575 | t-value | 0.9117 |
| 0.3 | pt | PS_glm | Treatment_2 | 0.4753 | 0.2195 | 2.1649 | t-value | 0.9001 |
| 0.3 | pt | PS_baseline | Treatment_2 | 0.4753 | 0.2195 | 2.1649 | t-value | 0.9001 |
| 0.3 | pt | PS_gbm | Treatment_2 | 0.5552 | 0.2239 | 2.4801 | t-value | 0.9109 |
| 0.3 | pt | PS_xgb | Treatment_2 | 0.5670 | 0.2259 | 2.5094 | t-value | 0.9081 |
| 0.3 | pt | PS_rf | Treatment_2 | 0.2724 | 0.5864 | 0.4645 | t-value | 0.8859 |
| 0.3 | pt | PS_twang | Treatment_2 | 0.4753 | 0.2195 | 2.1649 | t-value | 0.9001 |
| 0.3 | pt | PS_adj | Treatment_2 | 0.5410 | 0.9664 | 0.5598 | t-value | 0.9117 |
| 0.3 | pt | PS_adj_glm | Treatment_2 | 0.5410 | 0.9664 | 0.5598 | t-value | 0.9117 |
| 0.3 | pt | PS_adj_baseline | Treatment_2 | 0.5410 | 0.9664 | 0.5598 | t-value | 0.9117 |
| 0.3 | pt | PS_adj_gbm | Treatment_2 | 0.7845 | 0.2118 | 3.7034 | t-value | 0.9117 |
| 0.3 | pt | PS_adj_xgb | Treatment_2 | 0.7074 | 0.2782 | 2.5427 | t-value | 0.9117 |
| 0.3 | pt | PS_adj_rf | Treatment_2 | 0.8394 | 0.2291 | 3.6638 | t-value | 0.9117 |
| 0.3 | pt | PS_adj_twang | Treatment_2 | 0.5410 | 0.9664 | 0.5598 | t-value | 0.9117 |
| 0.5 | obs | ITT | Treatment_2 | 0.4937 | 0.1318 | 3.7451 | t-value | 0.6988 |
| 0.5 | obs | Naive_unweighted | Treatment_2 | 0.6474 | 0.1701 | 3.8054 | t-value | 0.9194 |
| 0.5 | obs | PS_glm | Treatment_2 | 0.7629 | 0.1815 | 4.2037 | t-value | 0.9131 |
| 0.5 | obs | PS_baseline | Treatment_2 | 0.7340 | 0.1688 | 4.3488 | t-value | 0.9142 |
| 0.5 | obs | PS_gbm | Treatment_2 | 0.6836 | 0.1720 | 3.9743 | t-value | 0.9205 |
| 0.5 | obs | PS_xgb | Treatment_2 | 0.6613 | 0.1677 | 3.9439 | t-value | 0.9187 |
| 0.5 | obs | PS_rf | Treatment_2 | 1.1299 | 0.3009 | 3.7554 | t-value | 0.9214 |
| 0.5 | obs | PS_twang | Treatment_2 | 0.7629 | 0.1815 | 4.2037 | t-value | 0.9131 |
| 0.5 | obs | PS_adj | Treatment_2 | 0.1268 | 0.3925 | 0.3231 | t-value | 0.9194 |
| 0.5 | obs | PS_adj_glm | Treatment_2 | 0.1268 | 0.3925 | 0.3231 | t-value | 0.9194 |
| 0.5 | obs | PS_adj_baseline | Treatment_2 | -0.1849 | 0.4450 | -0.4155 | t-value | 0.9194 |
| 0.5 | obs | PS_adj_gbm | Treatment_2 | 0.6371 | 0.1649 | 3.8648 | t-value | 0.9194 |
| 0.5 | obs | PS_adj_xgb | Treatment_2 | 0.6571 | 0.1637 | 4.0149 | t-value | 0.9194 |
| 0.5 | obs | PS_adj_rf | Treatment_2 | 0.6448 | 0.1703 | 3.7855 | t-value | 0.9194 |
| 0.5 | obs | PS_adj_twang | Treatment_2 | 0.1268 | 0.3925 | 0.3231 | t-value | 0.9194 |
| 0.5 | pt | ITT | Treatment_2 | 0.4937 | 0.1318 | 3.7451 | t-value | 0.6988 |
| 0.5 | pt | Naive_unweighted | Treatment_2 | 0.6826 | 0.1958 | 3.4855 | t-value | 0.9071 |
| 0.5 | pt | PS_glm | Treatment_2 | 0.6610 | 0.1861 | 3.5525 | t-value | 0.8974 |
| 0.5 | pt | PS_baseline | Treatment_2 | 0.6610 | 0.1861 | 3.5525 | t-value | 0.8974 |
| 0.5 | pt | PS_gbm | Treatment_2 | 0.6718 | 0.1943 | 3.4572 | t-value | 0.9069 |
| 0.5 | pt | PS_xgb | Treatment_2 | 0.6506 | 0.1921 | 3.3864 | t-value | 0.9064 |
| 0.5 | pt | PS_rf | Treatment_2 | 1.1027 | 0.3006 | 3.6678 | t-value | 0.8805 |
| 0.5 | pt | PS_twang | Treatment_2 | 0.6610 | 0.1861 | 3.5525 | t-value | 0.8974 |
| 0.5 | pt | PS_adj | Treatment_2 | -0.1783 | 0.6205 | -0.2874 | t-value | 0.9071 |
| 0.5 | pt | PS_adj_glm | Treatment_2 | -0.1783 | 0.6205 | -0.2874 | t-value | 0.9071 |
| 0.5 | pt | PS_adj_baseline | Treatment_2 | -0.1783 | 0.6205 | -0.2874 | t-value | 0.9071 |
| 0.5 | pt | PS_adj_gbm | Treatment_2 | 0.7069 | 0.1828 | 3.8671 | t-value | 0.9071 |
| 0.5 | pt | PS_adj_xgb | Treatment_2 | 0.7822 | 0.2007 | 3.8975 | t-value | 0.9071 |
| 0.5 | pt | PS_adj_rf | Treatment_2 | 0.5997 | 0.2105 | 2.8495 | t-value | 0.9071 |
| 0.5 | pt | PS_adj_twang | Treatment_2 | -0.1783 | 0.6205 | -0.2874 | t-value | 0.9071 |
| 0.7 | obs | ITT | Treatment_2 | 0.4476 | 0.1271 | 3.5207 | t-value | 0.7037 |
| 0.7 | obs | Naive_unweighted | Treatment_2 | 0.7286 | 0.1873 | 3.8891 | t-value | 0.9225 |
| 0.7 | obs | PS_glm | Treatment_2 | 0.5305 | 0.1864 | 2.8467 | t-value | 0.9141 |
| 0.7 | obs | PS_baseline | Treatment_2 | 0.5957 | 0.1804 | 3.3017 | t-value | 0.9180 |
| 0.7 | obs | PS_gbm | Treatment_2 | 0.6711 | 0.1888 | 3.5547 | t-value | 0.9235 |
| 0.7 | obs | PS_xgb | Treatment_2 | 0.6523 | 0.1942 | 3.3581 | t-value | 0.9214 |
| 0.7 | obs | PS_rf | Treatment_2 | 0.5854 | 0.4416 | 1.3258 | t-value | 0.9179 |
| 0.7 | obs | PS_twang | Treatment_2 | 0.5305 | 0.1864 | 2.8467 | t-value | 0.9141 |
| 0.7 | obs | PS_adj | Treatment_2 | 0.0217 | 0.4314 | 0.0504 | t-value | 0.9225 |
| 0.7 | obs | PS_adj_glm | Treatment_2 | 0.0217 | 0.4314 | 0.0504 | t-value | 0.9225 |
| 0.7 | obs | PS_adj_baseline | Treatment_2 | -0.6746 | 0.5120 | -1.3176 | t-value | 0.9225 |
| 0.7 | obs | PS_adj_gbm | Treatment_2 | 0.7196 | 0.1742 | 4.1296 | t-value | 0.9225 |
| 0.7 | obs | PS_adj_xgb | Treatment_2 | 0.6968 | 0.1845 | 3.7758 | t-value | 0.9225 |
| 0.7 | obs | PS_adj_rf | Treatment_2 | 0.7472 | 0.1900 | 3.9332 | t-value | 0.9225 |
| 0.7 | obs | PS_adj_twang | Treatment_2 | 0.0217 | 0.4314 | 0.0504 | t-value | 0.9225 |
| 0.7 | pt | ITT | Treatment_2 | 0.4476 | 0.1271 | 3.5207 | t-value | 0.7037 |
| 0.7 | pt | Naive_unweighted | Treatment_2 | 0.6226 | 0.2008 | 3.1003 | t-value | 0.9108 |
| 0.7 | pt | PS_glm | Treatment_2 | 0.4989 | 0.1968 | 2.5345 | t-value | 0.9029 |
| 0.7 | pt | PS_baseline | Treatment_2 | 0.4989 | 0.1968 | 2.5345 | t-value | 0.9029 |
| 0.7 | pt | PS_gbm | Treatment_2 | 0.6209 | 0.2004 | 3.0987 | t-value | 0.9104 |
| 0.7 | pt | PS_xgb | Treatment_2 | 0.6832 | 0.2012 | 3.3947 | t-value | 0.9080 |
| 0.7 | pt | PS_rf | Treatment_2 | 0.9427 | 0.2503 | 3.7663 | t-value | 0.9089 |
| 0.7 | pt | PS_twang | Treatment_2 | 0.4989 | 0.1968 | 2.5345 | t-value | 0.9029 |
| 0.7 | pt | PS_adj | Treatment_2 | 0.3471 | 0.6148 | 0.5645 | t-value | 0.9108 |
| 0.7 | pt | PS_adj_glm | Treatment_2 | 0.3471 | 0.6148 | 0.5645 | t-value | 0.9108 |
| 0.7 | pt | PS_adj_baseline | Treatment_2 | 0.3471 | 0.6148 | 0.5645 | t-value | 0.9108 |
| 0.7 | pt | PS_adj_gbm | Treatment_2 | 0.7281 | 0.1874 | 3.8857 | t-value | 0.9108 |
| 0.7 | pt | PS_adj_xgb | Treatment_2 | 0.6936 | 0.2048 | 3.3875 | t-value | 0.9108 |
| 0.7 | pt | PS_adj_rf | Treatment_2 | 0.6832 | 0.2118 | 3.2256 | t-value | 0.9108 |
| 0.7 | pt | PS_adj_twang | Treatment_2 | 0.3471 | 0.6148 | 0.5645 | t-value | 0.9108 |
| 0.9 | obs | ITT | Treatment_2 | 0.5107 | 0.1365 | 3.7423 | t-value | 0.7015 |
| 0.9 | obs | Naive_unweighted | Treatment_2 | 0.6051 | 0.1658 | 3.6505 | t-value | 0.9275 |
| 0.9 | obs | PS_glm | Treatment_2 | 0.4875 | 0.1692 | 2.8811 | t-value | 0.9198 |
| 0.9 | obs | PS_baseline | Treatment_2 | 0.5172 | 0.1630 | 3.1727 | t-value | 0.9237 |
| 0.9 | obs | PS_gbm | Treatment_2 | 0.6001 | 0.1640 | 3.6585 | t-value | 0.9277 |
| 0.9 | obs | PS_xgb | Treatment_2 | 0.5554 | 0.1695 | 3.2774 | t-value | 0.9277 |
| 0.9 | obs | PS_rf | Treatment_2 | 0.7359 | 0.1712 | 4.2981 | t-value | 0.8985 |
| 0.9 | obs | PS_twang | Treatment_2 | 0.4875 | 0.1692 | 2.8811 | t-value | 0.9198 |
| 0.9 | obs | PS_adj | Treatment_2 | 0.3501 | 0.3706 | 0.9447 | t-value | 0.9275 |
| 0.9 | obs | PS_adj_glm | Treatment_2 | 0.3501 | 0.3706 | 0.9447 | t-value | 0.9275 |
| 0.9 | obs | PS_adj_baseline | Treatment_2 | 0.0561 | 0.4061 | 0.1381 | t-value | 0.9275 |
| 0.9 | obs | PS_adj_gbm | Treatment_2 | 0.5889 | 0.1636 | 3.6002 | t-value | 0.9275 |
| 0.9 | obs | PS_adj_xgb | Treatment_2 | 0.5349 | 0.1712 | 3.1241 | t-value | 0.9275 |
| 0.9 | obs | PS_adj_rf | Treatment_2 | 0.5677 | 0.1742 | 3.2596 | t-value | 0.9275 |
| 0.9 | obs | PS_adj_twang | Treatment_2 | 0.3501 | 0.3706 | 0.9447 | t-value | 0.9275 |
| 0.9 | pt | ITT | Treatment_2 | 0.5107 | 0.1365 | 3.7423 | t-value | 0.7015 |
| 0.9 | pt | Naive_unweighted | Treatment_2 | 0.7875 | 0.1860 | 4.2331 | t-value | 0.9102 |
| 0.9 | pt | PS_glm | Treatment_2 | 0.6351 | 0.1794 | 3.5408 | t-value | 0.9054 |
| 0.9 | pt | PS_baseline | Treatment_2 | 0.6351 | 0.1794 | 3.5408 | t-value | 0.9054 |
| 0.9 | pt | PS_gbm | Treatment_2 | 0.7832 | 0.1756 | 4.4607 | t-value | 0.9103 |
| 0.9 | pt | PS_xgb | Treatment_2 | 0.8004 | 0.1936 | 4.1349 | t-value | 0.9104 |
| 0.9 | pt | PS_rf | Treatment_2 | 0.8704 | 0.1788 | 4.8671 | t-value | 0.8902 |
| 0.9 | pt | PS_twang | Treatment_2 | 0.6351 | 0.1794 | 3.5408 | t-value | 0.9054 |
| 0.9 | pt | PS_adj | Treatment_2 | 0.3278 | 0.5651 | 0.5801 | t-value | 0.9102 |
| 0.9 | pt | PS_adj_glm | Treatment_2 | 0.3278 | 0.5651 | 0.5801 | t-value | 0.9102 |
| 0.9 | pt | PS_adj_baseline | Treatment_2 | 0.3278 | 0.5651 | 0.5801 | t-value | 0.9102 |
| 0.9 | pt | PS_adj_gbm | Treatment_2 | 0.7623 | 0.1861 | 4.0975 | t-value | 0.9102 |
| 0.9 | pt | PS_adj_xgb | Treatment_2 | 0.6693 | 0.2071 | 3.2327 | t-value | 0.9102 |
| 0.9 | pt | PS_adj_rf | Treatment_2 | 0.5811 | 0.1858 | 3.1274 | t-value | 0.9102 |
| 0.9 | pt | PS_adj_twang | Treatment_2 | 0.3278 | 0.5651 | 0.5801 | t-value | 0.9102 |

------------------------------------------------------------------------

## 4. Visualizing Estimator Performance across Confounding Strength (r)

We plot the treatment effect estimates for the GLM, ML methods, and
ITT/PP baseline estimators to evaluate how they change with $`r`$:

``` r

ggplot(combined_results %>% filter(Term == "Treatment_2"), 
       aes(x = factor(r), y = Estimate, color = Method, group = Method)) +
  geom_point(position = position_dodge(width = 0.4), size = 2.5) +
  geom_errorbar(aes(ymin = Estimate - 1.96 * StdError, ymax = Estimate + 1.96 * StdError),
                position = position_dodge(width = 0.4), width = 0.2) +
  geom_hline(yintercept = 0.5, linetype = "dashed") +
  facet_wrap(~Level) +
  labs(
    title = "Treatment Effect Estimates across Confounding Parameter r",
    subtitle = "Dashed line: true effect of 0.5",
    x = "Confounding Strength (r)",
    y = "Treatment Effect Estimate (with 95% CI)"
  ) +
  theme_minimal()
```

![](vignette-2-corr-simulation_files/figure-html/plot-r-sweeps-1.png)
