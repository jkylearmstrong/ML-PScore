# TODO — MLPScore

Observations from the v0.9.15 separation review, roughly prioritized.

## Flow-through for upcoming pslongSim DGP features

The features themselves (adherence-model non-linearity, treatment-confounder
feedback, richer interactions) land in pslongSim; MLPScore only needs:

- [x] **var_map flow-through**: ensure `default_var_map()` / `validate_var_map()`
      accept new `NL_*` and feedback columns in `matching_features` /
      `repeated_features` without special-casing.
- [x] **Do NOT hand the GLM comparator the true interaction terms** — that would
      defeat the ML-vs-logistic comparison. Keep GLM recipes main-effects-only.
- [x] **Optional "oracle GLM" arm**: a comparator fitted with the true non-linear
      terms, as an upper-bound reference in the comparison figures.

## Hygiene

- [x] **Stop CRLF churn**: nearly every file shows as modified in `git status` due to
      line-ending normalization. Add a `.gitattributes` with `* text=auto` (plus
      `*.xls binary`, `*.xlsx binary`, `*.sas text`) and commit a one-time renormalize:
      `git add --renormalize .`
- [x] **Stop committing build artifacts**: `doc/`, `Meta/`, `build/`, and rendered
      `vignettes/*.html` are generated files; several were tracked at some point.
      Confirm they are ignored and removed from the index (`git rm -r --cached doc Meta build`).
- [x] **Drop `tidyverse` and `tidymodels` from Suggests**: CRAN discourages depending on
      meta-packages; the individual packages already appear explicitly.
- [x] **Regenerate `man/` via `devtools::document()`** — regenerated all Rd files via roxygen.

## Dependencies

- [x] **Strict 1-way separation from pslongSim**: Removed `pslongSim` from `Suggests` and `Remotes` in `DESCRIPTION` to maintain zero dependency.
- [ ] **Audit remaining Imports**: candidates for further demotion include
      `furrr`/`future` (only needed for parallel cross-fitting — could be conditional).
      `progressr`, `parallelly`, `readr`, `forcats`, and `stringr` were unused and are gone.
- [x] **`xgboost (>= 2.0.0)` pin is aggressive** — relaxed to `>= 1.7.0` to widen installability.

## Future structure

- [ ] **Shiny app spin-off**: if `inst/shiny/` grows beyond one file, consider a
      separate `MLPScoreApp` package so the core stays lean (decided against for now).
- [ ] **CRAN readiness**: run `devtools::check(remote = TRUE, manual = TRUE)`;
      resolve remaining NOTEs; verify `LICENSE` file format and `LazyData` size limits.

## Testing

- [ ] Enable the strict-CI refactor guards (`test-zz-refactor-guards.R` is currently
      skipped unconditionally) in a GitHub Actions workflow.
- [ ] Add a CI matrix (ubuntu/windows, R release/devel) via `usethis::use_github_action("check-standard")`.
