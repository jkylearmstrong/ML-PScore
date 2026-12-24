# Getting Started with MLPScore

## Introduction

The `MLPScore` R package provides a robust framework for machine
learning estimation, diagnostics, and statistical modeling of
longitudinal and patient-level propensity scores (PS). It compares
standard Intention-to-Treat (ITT) and naive adherence-subset estimates
against machine-learning-enhanced propensity-score weighted estimators.

The primary estimand targeted by the adherence-selection weighting
workflow is the treatment effect within an adherence-defined analysis
subset, adjusting for the selection bias of who becomes adherent enough
to enter that subset.

This tutorial guides you through loading a simulated trial, running
propensity score models, assessing balance diagnostics, fitting
longitudinal weighted outcome models, and visualizing the results.

### Detailed Static Analysis Vignettes

For step-by-step biostatistical analyses of specific study cohorts and
simulations without running full dynamic pipelines, see: - **[Vignette
1: Trial
Analysis](https://jkylearmstrong.github.io/ML-PScore/articles/vignette-1-trial-analysis.md)**:
Evaluates a simulated trial across several outcomes and adherence
measures. - **[Vignette 2: Correlation Simulation
Analysis](https://jkylearmstrong.github.io/ML-PScore/articles/vignette-2-corr-simulation.md)**:
Investigates the impact of correlation parameters ($`r`$) representing
confounding strength. - **[Vignette 3: Automated Analysis
Wrapper](https://jkylearmstrong.github.io/ML-PScore/articles/vignette-3-pipeline-wrapper.md)**:
Runs the complete propensity evaluation pipeline on the packaged
`adherence_trial` dataset.

------------------------------------------------------------------------

## 1. Loading Simulated Trial Data

`sim_data` is a simulated three-arm trial of 300 patients with three
visits each and mean adherence of about 80%. It was generated with
[`pslongSim`](https://github.com/jkylearmstrong/pslongSim), the
companion package for simulating longitudinal trials. The true effects
relative to `Treatment_1` are 1 for `Treatment_2` and 2 for
`Treatment_3`.

``` r

library(MLPScore)
library(dplyr)
#> 
#> Attaching package: 'dplyr'
#> The following objects are masked from 'package:stats':
#> 
#>     filter, lag
#> The following objects are masked from 'package:base':
#> 
#>     intersect, setdiff, setequal, union
library(ggplot2)

data("sim_data", package = "MLPScore")
head(sim_data)
#>   PatientID VisitNumber   Treatment Age GenderMale BaselineBiomarker  Biomarker
#> 1     P0001           1 Treatment_2  55          0         -1.098062 -1.0980617
#> 2     P0001           2 Treatment_2  55          0         -1.098062 -0.5661199
#> 3     P0001           3 Treatment_2  55          0         -1.098062 -0.7893227
#> 4     P0002           1 Treatment_1  62          1         -1.062183 -1.0621830
#> 5     P0002           2 Treatment_1  62          1         -1.062183 -0.7291996
#> 6     P0002           3 Treatment_1  62          1         -1.062183 -0.4075689
#>   SideEffect Adherence Compliant   Outcome
#> 1          0 0.2678140         0  9.259116
#> 2          0 0.3391280         0 11.320025
#> 3          0 0.3607793         0 11.119164
#> 4          1 0.6363893         0  8.274832
#> 5          0 0.9149193         1 11.263551
#> 6          0 0.9825875         1 10.523490
```

[`default_var_map()`](https://jkylearmstrong.github.io/ML-PScore/reference/default_var_map.md)
tells the package which columns to use. The other roles, such as the
patient ID and outcome, already match the default names:

``` r

sim_map <- default_var_map(
  matching_features = c("Age", "GenderMale", "BaselineBiomarker"),
  repeated_features = c("SideEffect", "Biomarker")
)
```

To simulate your own trial, use `pslongSim` directly. The exact code
behind every packaged dataset is in
[`data-raw/example_data.R`](https://github.com/jkylearmstrong/ML-PScore/blob/master/data-raw/example_data.R).

------------------------------------------------------------------------

## 2. Estimating Propensity Scores & Weights

We estimate the propensity scores (probabilities of being
compliant/completer) using: - Generalized Linear Models (GLM) - Gradient
Boosting Machines (GBM via `gbm`) - Random Forests (via `ranger`) -
XGBoost (via `xgboost`) - Generalized Boosted Models (via `twang`)

The model can be fit at the patient level (`level = "pt"`) or the
individual observation level (`level = "obs"`). At the patient level, a
patient is adherent when their mean adherence after the first visit is
at or above the threshold, and the returned `Compliant` column holds
that patient-level value.

``` r

weighted_data <- estimate_ps_and_weights(
  sim_data, 
  level = "pt", 
  var_map = sim_map,
  compliance_threshold = 0.80, 
  stabilize = TRUE,
  seed = 12345
)
head(weighted_data %>% select(PatientID, VisitNumber, Compliant, ps_glm, w_glm, ps_gbm, w_gbm))
#> MLPScore Result Object (data.frame subclass)
#> =========================================
#> Analysis level:      pt
#> Propensity target:   compliance
#> Estimand label:      adherent-patient contrast (legacy PP_pt)
#> Observations:        6
#> 
#> Propensity Score Clipping Rates:
#>       Method Clipped_Low Clipped_High
#>       ps_glm   0 (0.00%)    0 (0.00%)
#>  ps_baseline   0 (0.00%)    0 (0.00%)
#>       ps_gbm   0 (0.00%)    0 (0.00%)
#>       ps_xgb   0 (0.00%)    0 (0.00%)
#>        ps_rf   0 (0.00%)    0 (0.00%)
#>     ps_twang   0 (0.00%)    0 (0.00%)
#> 
#> Weight Distribution Diagnostics:
#>  Weight   Min   Max  Mean ESS
#>   w_glm 0.931 1.207 1.069 5.9
#>   w_gbm 0.895 1.118 1.006 5.9
```

------------------------------------------------------------------------

## 3. Balance Diagnostics & Effective Sample Size

Before running outcome models, we evaluate whether propensity weighting
successfully balanced our covariates (such as `Age` and
`BaselineBiomarker`) and check for positivity violations.

Compute standard diagnostics:

``` r

diagnostics <- calculate_ps_diagnostics(weighted_data, var_map = sim_map)
print(diagnostics)
#> MLPScore Diagnostics Object
#> ----------------------------
#> Balanced Covariates (SMD):
#> # A tibble: 4 × 8
#>   Variable         Unweighted    w_glm w_baseline   w_gbm  w_xgb    w_rf w_twang
#>   <chr>                 <dbl>    <dbl>      <dbl>   <dbl>  <dbl>   <dbl>   <dbl>
#> 1 Age                 -0.0816 -0.0329    -0.0329  -0.0855 -0.106 -0.0371  -0.128
#> 2 GenderMale           0.148   0.00830    0.00830  0.141   0.123  0.124    0.207
#> 3 BaselineBiomark…     0.472  -0.00176   -0.00176  0.309   0.263  0.0483  -0.250
#> 4 VisitNumber          0       0          0        0       0      0        0    
#> 
#> Effective Sample Sizes (ESS):
#>                Method      ESS Original_N
#> w_glm           w_glm 839.4801        900
#> w_baseline w_baseline 839.4801        900
#> w_gbm           w_gbm 885.9915        900
#> w_xgb           w_xgb 862.7195        900
#> w_rf             w_rf 779.8190        900
#> w_twang       w_twang 509.5809        900
#> 
#> Overlap summary (PS range by method):
#> # A tibble: 6 × 4
#>   Method        min   max     n
#>   <chr>       <dbl> <dbl> <int>
#> 1 ps_baseline 0.353 0.895   900
#> 2 ps_gbm      0.515 0.810   900
#> 3 ps_glm      0.353 0.895   900
#> 4 ps_rf       0.181 0.917   900
#> 5 ps_twang    0.128 0.979   900
#> 6 ps_xgb      0.315 0.838   900
```

We can also plot the propensity score overlap across compliance groups
to ensure positivity:

``` r

plot_ps_diagnostics(diagnostics)
```

![](mlpscore-tutorial_files/figure-html/plot-diagnostics-1.png)

------------------------------------------------------------------------

## 4. Comparing Treatment Effect Estimators

We extract the target analytical populations (ITT, Per-Protocol at
patient level, and Per-Protocol at observation level) and fit the
comparative outcome models. The package supports continuous and binary
outcomes.

For weighted models, `MLPScore` fits marginal longitudinal models using
[`survey::svyglm`](https://rdrr.io/pkg/survey/man/svyglm.html) with
cluster-robust standard errors clustering on `PatientID`, accounting for
within-patient correlation.

### Statistical Assumptions & Caveats

Users should be aware of key statistical properties when interpreting
results from this package: 1. **PP_obs Weighting Limitation**: The
Per-Protocol observation-level (`PP_obs`) weighting is *cross-sectional
(per-visit)* rather than a cumulative Inverse Probability of Censoring
Weighting (IPCW). It corrects for selection into compliance at each
visit independently on its own margin, assuming no unmeasured
time-varying confounding, but does not accumulate compliance histories
over time. 2. **AIPW needs treatment scores**:
[`fit_aipw()`](https://jkylearmstrong.github.io/ML-PScore/reference/fit_aipw.md)
is doubly robust and cross-fits a linear or logistic outcome model. It
needs the probability of treatment, so estimate the scores with
`ps_target = "treatment"` (two arms only). It stops with an error if
given adherence scores. It estimates the treatment effect in the full
intent-to-treat cohort, not in the adherent subset. 3. **Fixed-Weights
SEs**: Standard errors computed for propensity-score weighted estimators
treat the estimated weights as fixed and known. In small samples or
under model misspecification, this may slightly understate or overstate
outcome variance.

With `include_interaction = FALSE`, each estimate is the average
difference between arms over all visits. The default, `TRUE`, instead
reports the treatment-by-visit slope, which is the change in that
difference per visit.

``` r

populations <- get_comparison_populations(weighted_data, threshold_pt = 0.80, var_map = sim_map)
#> PP_obs is the package's per-visit adherent subset.
#> ℹ Weighting is cross-sectional (per-visit), not cumulative IPCW. See ?get_comparison_populations for estimand details.
#> This message is displayed once per session.
results <- summarize_comparisons(weighted_data, populations, level = "pt", var_map = sim_map, include_interaction = FALSE)
print(results)
#> # A tibble: 30 × 16
#>    Method           Term        Estimate StdError Statistic StatName ModelClass
#>    <chr>            <chr>          <dbl>    <dbl>     <dbl> <chr>    <chr>     
#>  1 ITT              Treatment_2     1.05    0.162      6.49 t-value  lmerMod   
#>  2 ITT              Treatment_3     2.02    0.163     12.4  t-value  lmerMod   
#>  3 Naive_unweighted Treatment_2     1.04    0.185      5.63 t-value  lmerMod   
#>  4 Naive_unweighted Treatment_3     2.01    0.184     10.9  t-value  lmerMod   
#>  5 PS_glm           Treatment_2     1.05    0.184      5.69 t-value  svyglm    
#>  6 PS_glm           Treatment_3     1.96    0.189     10.4  t-value  svyglm    
#>  7 PS_baseline      Treatment_2     1.05    0.184      5.69 t-value  svyglm    
#>  8 PS_baseline      Treatment_3     1.96    0.189     10.4  t-value  svyglm    
#>  9 PS_gbm           Treatment_2     1.03    0.188      5.49 t-value  svyglm    
#> 10 PS_gbm           Treatment_3     1.99    0.189     10.6  t-value  svyglm    
#> # ℹ 20 more rows
#> # ℹ 9 more variables: observed_adherence_rate <dbl>, Population <chr>,
#> #   Estimand <chr>, VarianceMethod <chr>, Level <chr>, n_itt <int>,
#> #   n_completer <int>, n_unique_patients_itt <int>,
#> #   n_unique_patients_completer <int>
```

------------------------------------------------------------------------

## 5. Visualizing the Estimates

Use the built-in plotting utilities to compare estimates against the
true effects (1 for `Treatment_2` and 2 for `Treatment_3`):

``` r

true_effects <- c("Treatment_2" = 1.0, "Treatment_3" = 2.0)
plot_itt_vs_ps_pt(results, true_effects = true_effects)
```

![](mlpscore-tutorial_files/figure-html/plot-estimates-1.png)

------------------------------------------------------------------------

## 6. Running Simulation Sweeps

For large parameter sweeps (e.g., over confounding strength `rho_uv`),
use the [`pslongSim`](https://github.com/jkylearmstrong/pslongSim)
package, which provides `run_scenario_sweep()`,
`run_full_simulation_matrix()`, and parallel execution via `furrr`. The
`MLPScore` package focuses on estimation, diagnostics, and trial-data
workflows.

------------------------------------------------------------------------

## 7. Real Data Analysis Wrapper

[`run_real_data_analysis()`](https://jkylearmstrong.github.io/ML-PScore/reference/run_real_data_analysis.md)
runs the whole pipeline on a trial laid out like `adherence_trial`. By
default it uses `adherence_trial`, a synthetic dataset simulated with
`pslongSim`:

``` r

# Run the pipeline on the default synthetic trial
real_results <- run_real_data_analysis(compliance_threshold = 0.80, seed = 54321)
#> Warning in run_real_data_analysis(compliance_threshold = 0.8, seed = 54321):
#> ConcurrentMedication not found in data; column will be omitted from
#> repeated_features.
#> Warning in run_real_data_analysis(compliance_threshold = 0.8, seed = 54321):
#> SymptomScore not found in data; column will be omitted from repeated_features.
names(real_results)
#> [1] "results_obs"     "results_pt"      "diagnostics_obs" "diagnostics_pt"
head(real_results$results_obs)
#> # A tibble: 6 × 16
#>   Method           Term  Estimate StdError Statistic StatName ModelClass
#>   <chr>            <chr>    <dbl>    <dbl>     <dbl> <chr>    <chr>     
#> 1 ITT              I        0.843    0.161      5.23 t-value  lmerMod   
#> 2 Naive_unweighted I        0.619    0.207      2.99 t-value  lmerMod   
#> 3 PS_glm           I        0.906    0.279      3.25 t-value  svyglm    
#> 4 PS_baseline      I        0.904    0.272      3.32 t-value  svyglm    
#> 5 PS_gbm           I        0.808    0.260      3.11 t-value  svyglm    
#> 6 PS_xgb           I        0.712    0.222      3.20 t-value  svyglm    
#> # ℹ 9 more variables: observed_adherence_rate <dbl>, Population <chr>,
#> #   Estimand <chr>, VarianceMethod <chr>, Level <chr>, n_itt <int>,
#> #   n_completer <int>, n_unique_patients_itt <int>,
#> #   n_unique_patients_completer <int>
```

This completes the introductory tutorial. For detailed API
specifications, refer to the individual function documentations.

------------------------------------------------------------------------

## 8. Working with Simulated Data at ~80% Mean Adherence

In `sim_data`, mean adherence is about 80% and treatment does not affect
adherence, so compliance is similar across arms.

``` r

data("sim_data", package = "MLPScore")
sim_high_adh <- sim_data

# Mean adherence, and the share of visits at or above the 80% cutoff
mean(sim_high_adh$Adherence)
#> [1] 0.7985247
mean(sim_high_adh$Compliant == 1)
#> [1] 0.6188889
```

------------------------------------------------------------------------

## 9. Per-Protocol Analysis at Multiple Adherence Cutoffs

The package supports running per-protocol analyses across a vector of
adherence thresholds (e.g., 0.70, 0.80, and 0.90). The
[`run_per_protocol_analysis()`](https://jkylearmstrong.github.io/ML-PScore/reference/run_per_protocol_analysis.md)
function automates the full pipeline (PS estimation, population
extraction, outcome comparison) for each cutoff in a single call.

``` r

# Run per-protocol analysis at three adherence thresholds
pp_results <- run_per_protocol_analysis(
  dat             = sim_high_adh,
  cutoffs         = c(0.7, 0.8, 0.9),
  level           = "pt",
  var_map         = sim_map,
  ps_target       = "completer",   # propensity for being a completer
  seed            = 12345,
  include_interaction = FALSE
)

# Each entry contains: cutoff, weighted_data, populations, results
names(pp_results)  # "cutoff_0.7", "cutoff_0.8", "cutoff_0.9"

# Summarize n_completer and key estimates for each cutoff
lapply(pp_results, function(x) {
  if (is.null(x$results)) return(NULL)
  data.frame(
    cutoff       = x$cutoff,
    n_completer  = x$results$n_completer[1],
    PS_glm_est   = x$results$Estimate[x$results$Method == "PS_glm" &
                                       x$results$Term   == "Treatment_2"][1]
  )
})
```

------------------------------------------------------------------------

## 10. Propensity Score for Completers vs. Treatment Assignment

The package supports two propensity score targets, controlled by the
`ps_target` argument:

- **`"completer"` (default)**: Models P(Compliant = 1 \| Treatment,
  Covariates). This is the propensity for adherence completion, adjusted
  for treatment and baseline covariates. Weights correct for selection
  bias into compliance.

- **`"treatment"`**: Models P(Treatment = 1 \| Covariates), the standard
  IPTW propensity score that requires exactly 2 treatment levels.
  Weights correct for imbalance in baseline covariates between treatment
  arms in the full cohort. They do not correct for selection into
  adherence, so `PS_*` rows, which are fitted on adherent patients or
  visits, can still be biased by it. These are the scores that
  [`fit_aipw()`](https://jkylearmstrong.github.io/ML-PScore/reference/fit_aipw.md)
  needs.

``` r

# --- Completer PS ---
weighted_completer <- estimate_ps_and_weights(
  sim_high_adh,
  level               = "pt",
  var_map             = sim_map,
  compliance_threshold = 0.80,
  ps_target           = "completer",
  seed                = 12345
)

pops_completer   <- get_comparison_populations(weighted_completer, threshold_pt = 0.80, var_map = sim_map)
results_completer <- summarize_comparisons(weighted_completer, pops_completer, level = "pt", var_map = sim_map, include_interaction = FALSE)

# --- Treatment PS (standard IPTW) ---
two_arm <- sim_high_adh %>%
  filter(Treatment != "Treatment_3") %>%
  mutate(Treatment = droplevels(Treatment))

weighted_treatment <- estimate_ps_and_weights(
  two_arm,
  level               = "pt",
  var_map             = sim_map,
  compliance_threshold = 0.80,
  ps_target           = "treatment",
  seed                = 12345
)

pops_treatment   <- get_comparison_populations(weighted_treatment, threshold_pt = 0.80, var_map = sim_map)
results_treatment <- summarize_comparisons(weighted_treatment, pops_treatment, level = "pt", var_map = sim_map, include_interaction = FALSE)

# Compare GLM estimates under each PS definition
cat("Completer PS - PS_glm estimate:\n")
print(results_completer[results_completer$Method == "PS_glm", c("Method", "Term", "Estimate")])
cat("\nTreatment PS (standard IPTW) - PS_glm estimate:\n")
print(results_treatment[results_treatment$Method == "PS_glm", c("Method", "Term", "Estimate")])
```

The user controls which baseline covariates enter the PS model through
`var_map$matching_features`. For the completer PS, treatment is
automatically included as a predictor; for the treatment PS it is the
outcome and is excluded.

------------------------------------------------------------------------

## 11. Packaged Datasets

All packaged datasets are simulated with `pslongSim`; none contains
patient data.

- **`sim_data`**: three-arm trial with mean adherence of about 80% (900
  rows). Used in this tutorial.
- **`adherence_trial`**: two-arm trial with two adherence measures (750
  rows). The default for
  [`run_real_data_analysis()`](https://jkylearmstrong.github.io/ML-PScore/reference/run_real_data_analysis.md).
- **`corr_simulation`**: two-arm trials at five levels of unmeasured
  confounding (5,000 rows). See Vignette 2.

------------------------------------------------------------------------

## 12. Automated Pipeline Across Multiple Cutoffs

You can sweep
[`run_real_data_analysis()`](https://jkylearmstrong.github.io/ML-PScore/reference/run_real_data_analysis.md)
over several adherence cutoffs. To analyze your own trial, pass it as
`data`:

``` r

cutoffs <- c(0.7, 0.8, 0.9)

all_results <- lapply(cutoffs, function(cutoff) {
  run_real_data_analysis(
    data                 = adherence_trial,
    compliance_threshold = cutoff,
    ps_target            = "compliance",
    seed                 = 12345
  )
}) |> setNames(paste0("cutoff_", cutoffs))

# Results at the 80% cutoff
all_results$cutoff_0.8$results_pt[, c("Method", "Term", "Estimate")]
```

------------------------------------------------------------------------

## 13. Advanced: Modeling Complex Interactions (GLM vs. Random Forest)

In many clinical settings, propensity to adhere or receive treatment
might depend on complex, non-linear relationships or interactions among
covariates (e.g., an interaction where treatment is only taken if *both*
age and severity are high, or a circular boundary). Traditional logistic
regression (GLM) only models main effects unless interaction/polynomial
terms are manually specified. In contrast, tree-based models like Random
Forest (`ranger`) or XGBoost can automatically detect these patterns.

Below, we simulate a dataset where the true probability of compliance is
governed by an XOR-like interaction between two features, $`X_1`$ and
$`X_2`$. We then fit both the GLM and Random Forest propensity models
and compare their classification performance using ROC-AUC.

``` r

# 1. Simulate data with an XOR-like interaction
set.seed(42)
n_patients <- 500
x1 <- rnorm(n_patients)
x2 <- rnorm(n_patients)

# XOR-like interaction: high probability if both are positive or both are negative.
# A linear logistic model with only main effects will not detect this pattern.
lp <- 3.0 * (x1 * x2)
p_true <- 1 / (1 + exp(-lp))
compliant <- rbinom(n_patients, 1, p_true)

sim_xor <- data.frame(
  PatientID = paste0("P", 1:n_patients),
  VisitNumber = 1,
  Treatment = factor(sample(c("Treatment_1", "Treatment_2"), n_patients, replace = TRUE)),
  X1 = x1,
  X2 = x2,
  Compliant = factor(compliant, levels = c(0, 1)),
  Adherence = compliant,
  Outcome = rnorm(n_patients) # dummy outcome
)

# 2. Define the variable map mapping our non-linear features
v_map_xor <- default_var_map(
  id = "PatientID",
  visit = "VisitNumber",
  treatment = "Treatment",
  outcome = "Outcome",
  adherence = "Adherence",
  matching_features = c("X1", "X2")
)

# 3. Fit propensity models using estimate_ps_and_weights
# We use a small number of trees for speed in the vignette
ctl_xor <- ps_control(
  n_folds = 3,
  trees = list(rf = 50, xgb = 50, gbm = 50, twang = 50)
)

weighted_xor <- estimate_ps_and_weights(
  sim_xor,
  level = "pt",
  var_map = v_map_xor,
  control = ctl_xor,
  seed = 42
)

# 4. Compare ROC-AUC of GLM vs. Random Forest
cal_glm <- get_calibration_data(weighted_xor, ps_col = "ps_glm", var_map = v_map_xor)
cal_rf  <- get_calibration_data(weighted_xor, ps_col = "ps_rf", var_map = v_map_xor)

auc_glm <- attr(cal_glm, "roc_auc")
auc_rf  <- attr(cal_rf, "roc_auc")

cat(sprintf("GLM (Logistic Regression) ROC-AUC: %.3f\n", auc_glm))
#> GLM (Logistic Regression) ROC-AUC: 0.472
cat(sprintf("Random Forest Propensity ROC-AUC:  %.3f\n", auc_rf))
#> Random Forest Propensity ROC-AUC:  0.774
```

As demonstrated, the Random Forest model achieves a much higher ROC-AUC
(typically \> 0.75) compared to the standard logistic regression model
(which remains near 0.50, equivalent to random guessing), as it is able
to detect the multi-dimensional interaction without manual formula
specification.
