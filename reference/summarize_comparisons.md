# Extract Treatment Effect Estimates and Compare Methods

Fits the specified outcome models across comparison populations (ITT,
Per-Protocol) and computes robust standard errors using sandwich
estimators.

## Usage

``` r
summarize_comparisons(
  weighted_data,
  populations,
  level = c("pt", "obs"),
  var_map = default_var_map(),
  outcome_type = NULL,
  include_interaction = TRUE,
  fallback_to_model_se = FALSE,
  estimate_aipw = FALSE,
  corstr = NULL,
  ps_clip_bounds = c(0.01, 0.99),
  ps_inference = c("analytic", "bootstrap"),
  bootstrap_reps = 200,
  bootstrap_seed = NULL,
  sandwich_lme4 = FALSE
)
```

## Arguments

- weighted_data:

  Augmented data frame from `estimate_ps_and_weights`.

- populations:

  List of comparison populations from `get_comparison_populations`.

- level:

  Character string, either "pt" (patient-level) or "obs"
  (observation-level).

- var_map:

  Named list mapping variable names (defaults to
  [`default_var_map()`](https://jkylearmstrong.github.io/ML-PScore/reference/default_var_map.md)).

- outcome_type:

  character string representing type of outcome ("continuous" or
  "binary").

- include_interaction:

  logical, whether to include Treatment \* VisitNumber interaction
  (default TRUE)

- fallback_to_model_se:

  logical, whether to fall back to naive standard errors if robust SE
  calculation fails.

- estimate_aipw:

  logical, whether to estimate AIPW. Requires scores estimated with
  `ps_target = "treatment"`. AIPW rows use the full intent-to-treat
  cohort and average over all visits, whatever `include_interaction` is.

- corstr:

  character string, correlation structure for GEE models.

- ps_clip_bounds:

  numeric vector of length 2, bounds to clip propensity scores. Defaults
  to `c(0.01, 0.99)`.

- ps_inference:

  character string. `"analytic"` (default) uses the fitted model's
  sandwich/influence-function standard errors. `"bootstrap"`
  re-estimates PS models on bootstrap resamples for PS-weighted
  estimators.

- bootstrap_reps:

  Integer number of bootstrap replicates when
  `ps_inference = "bootstrap"`.

- bootstrap_seed:

  Optional integer base seed for bootstrap inference.

- sandwich_lme4:

  Logical, whether to use sandwich variance estimation for lme4 models.
  Defaults to FALSE.

## Value

A data frame summarizing treatment effect estimates across methods

## Examples

``` r
set.seed(1)
dat <- data.frame(
  PatientID = paste0("P", rep(1:10, each = 2)),
  VisitNumber = rep(1:2, 10),
  Treatment = factor(rep(c("Treatment_1", "Treatment_2"), 10)),
  Age = rnorm(20, 50, 10),
  DiseaseSeverity = runif(20, 1, 10),
  ComorbidityIndex = rpois(20, 1),
  ConcurrentMedication = rbinom(20, 1, 0.3),
  SymptomScore = rnorm(20, 10, 3),
  Adherence = runif(20, 0.4, 1),
  Outcome = rnorm(20, 10, 2)
)
dat$Compliant <- factor(as.integer(dat$Adherence >= 0.8), levels = c(0, 1))
weighted <- estimate_ps_and_weights(dat, level = "obs", seed = 3)
#> Warning: n_folds=5 with n_patients=10 gives <=5 patients per fold. XGBoost inner CV may fail. Reducing n_folds to 2.
#> Warning: glm.fit: algorithm did not converge
#> Warning: glm.fit: fitted probabilities numerically 0 or 1 occurred
#> Warning: glm.fit: algorithm did not converge
#> Warning: glm.fit: fitted probabilities numerically 0 or 1 occurred
#> Warning: Extreme class imbalance (minority class size = 2 < 10). Using GLM predictions for ps_twang.
#> Warning: Extreme class imbalance (minority class size = 2 < 10). Using GLM predictions for ps_twang.
#> Warning: There were 3 warnings in `dplyr::mutate()`.
#> The first warning was:
#> ℹ In argument: `w_glm = compute_stabilized_weights(...)`.
#> Caused by warning:
#> ! clip_bounds [0.01, 0.99] are compressing 70.0% of propensity scores (14 of 20 observations).
#> ℹ This level of clipping suggests a severe positivity (overlap) violation. Run check_positivity() to diagnose the issue. Consider widening clip_bounds with caution, trimming non-overlapping units, or reconsidering covariate balance.
#> ℹ Run `dplyr::last_dplyr_warnings()` to see the 2 remaining warnings.
pops <- get_comparison_populations(weighted)
#> PP_obs is the package's per-visit adherent subset.
#> ℹ Weighting is cross-sectional (per-visit), not cumulative IPCW. See ?get_comparison_populations for estimand details.
#> This message is displayed once per session.
summarize_comparisons(weighted, pops, level = "obs")
#> fixed-effect model matrix is rank deficient so dropping 2 columns / coefficients
#> Warning: Model 'Outcome ~ Treatment * VisitNumber + (1 | PatientID)' has 2 NA coefficients (rank deficiency). Likely cause: collinear or constant covariates.
#> Warning: Model 'Outcome ~ Treatment * VisitNumber' has 2 NA coefficients (rank deficiency). Likely cause: collinear or constant covariates.
#> Warning: Model 'Outcome ~ Treatment * VisitNumber + ps_glm_centered * Treatment + Age + DiseaseSeverity + ComorbidityIndex + ConcurrentMedication + SymptomScore' has 7 NA coefficients (rank deficiency). Likely cause: collinear or constant covariates.
#> Warning: Model 'Outcome ~ Treatment * VisitNumber + ps_glm_centered * Treatment + Age + DiseaseSeverity + ComorbidityIndex + ConcurrentMedication + SymptomScore' has 7 NA coefficients (rank deficiency). Likely cause: collinear or constant covariates.
#> Warning: Model 'Outcome ~ Treatment * VisitNumber + ps_baseline_centered * Treatment + Age + DiseaseSeverity + ComorbidityIndex + ConcurrentMedication + SymptomScore' has 7 NA coefficients (rank deficiency). Likely cause: collinear or constant covariates.
#> Warning: Model 'Outcome ~ Treatment * VisitNumber + Age + DiseaseSeverity + ComorbidityIndex + ConcurrentMedication + SymptomScore' has 5 NA coefficients (rank deficiency). Likely cause: collinear or constant covariates.
#> Warning: Model 'Outcome ~ Treatment * VisitNumber + Age + DiseaseSeverity + ComorbidityIndex + ConcurrentMedication + SymptomScore' has 5 NA coefficients (rank deficiency). Likely cause: collinear or constant covariates.
#> Warning: Model 'Outcome ~ Treatment * VisitNumber + Age + DiseaseSeverity + ComorbidityIndex + ConcurrentMedication + SymptomScore' has 5 NA coefficients (rank deficiency). Likely cause: collinear or constant covariates.
#> Warning: Model 'Outcome ~ Treatment * VisitNumber + ps_twang_centered * Treatment + Age + DiseaseSeverity + ComorbidityIndex + ConcurrentMedication + SymptomScore' has 7 NA coefficients (rank deficiency). Likely cause: collinear or constant covariates.
#> Registered S3 method overwritten by 'clubSandwich':
#>   method    from    
#>   bread.mlm sandwich
#> # A tibble: 15 × 16
#>    Method           Term        Estimate StdError Statistic StatName ModelClass
#>    <chr>            <chr>          <dbl>    <dbl>     <dbl> <chr>    <chr>     
#>  1 ITT              Treatment_2  -0.457    0.797    -0.573  t-value  lmerMod   
#>  2 Naive_unweighted Treatment_2  -0.0624   1.30     -0.0481 t-value  lm        
#>  3 PS_glm           Treatment_2  -1.72     0.0894  -19.3    t-value  svyglm    
#>  4 PS_baseline      Treatment_2  -1.59     0.243    -6.52   t-value  svyglm    
#>  5 PS_gbm           Treatment_2  -0.0689   1.06     -0.0652 t-value  svyglm    
#>  6 PS_xgb           Treatment_2  -0.0624   1.06     -0.0590 t-value  svyglm    
#>  7 PS_rf            Treatment_2  -0.0647   1.06     -0.0612 t-value  svyglm    
#>  8 PS_twang         Treatment_2  -1.72     0.0894  -19.3    t-value  svyglm    
#>  9 PS_adj           Treatment_2  -4.39     0      -Inf      t-value  lm        
#> 10 PS_adj_glm       Treatment_2  -4.39     0      -Inf      t-value  lm        
#> 11 PS_adj_baseline  Treatment_2  -9.67     0      -Inf      t-value  lm        
#> 12 PS_adj_gbm       Treatment_2  -0.202    0      -Inf      t-value  lm        
#> 13 PS_adj_xgb       Treatment_2  -0.202    0      -Inf      t-value  lm        
#> 14 PS_adj_rf        Treatment_2  -0.202    0      -Inf      t-value  lm        
#> 15 PS_adj_twang     Treatment_2  -4.39     0      -Inf      t-value  lm        
#> # ℹ 9 more variables: observed_adherence_rate <dbl>, Population <chr>,
#> #   Estimand <chr>, VarianceMethod <chr>, Level <chr>, n_itt <int>,
#> #   n_completer <int>, n_unique_patients_itt <int>,
#> #   n_unique_patients_completer <int>
```
