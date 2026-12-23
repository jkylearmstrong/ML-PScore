# Estimand Choice — MLPScore

## Decision

**Option B — Completer Population** has been chosen as the primary estimand for
PS-weighted outcome models.

Specifically, PS-weighted models (`PS_glm`, `PS_baseline`, `PS_gbm`, `PS_xgb`,
`PS_rf`, `PS_twang`, `PS_cov_adj`) are fitted using the **per-protocol
completer population** (`completer_pop`), defined as patients (or visits) whose
observed adherence meets or exceeds `compliance_threshold`.  The propensity
score weights within this subpopulation re-weight completers to resemble the
full trial population with respect to measured baseline covariates, recovering a
**PS-weighted per-protocol estimand**.

The unweighted `Naive_unweighted` model and the `ITT` model continue to use the
full ITT and completer populations respectively, providing reference comparisons.

## Consequence for Sample Size

The weighted models are fitted on completers only, so they do not keep the full
ITT sample size.

## Helper Function

`estimand_choice()` in `R/helpers.R` returns `"completer"`, documenting this
decision programmatically for downstream tests and reports.
