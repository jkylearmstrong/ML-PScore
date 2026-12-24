# Separation of Concerns: MLPScore vs. pslongSim

This repository (**MLPScore**) is the core library containing machine
learning propensity score estimation and outcome model methods for
clinical trial data.

## Division of Concerns

- **MLPScore Package**: Solely responsible for propensity score
  estimation (GLM, Random Forest, XGBoost, TWANG), diagnostics,
  covariate adjustments, and AIPW outcomes. It maintains no simulation
  logic.
- **pslongSim Package**: Responsible for generating synthetic datasets
  and running simulation study sweeps.
- **Testing & Vignettes**: Rather than maintaining a full simulation
  engine inside `MLPScore` to run its tests and vignette documentation,
  the package operates on pre-generated synthetic datasets (`sim_data`,
  `adherence_trial`, `corr_simulation`), built with pslongSim by
  `data-raw/example_data.R`, and lightweight testing mock helpers.

## Architecture

      ┌───────────────────────┐
      │   MLPScore Package    │ <─── (Estimation Methods)
      └───────────▲───────────┘
                  │
      ┌───────────────────┐    ┌─────────────────┐
      │ MLPScore (Package)│───>│  mlpscore_pipeline│
      │ - PS Estimations  │    │  (Orchestration)│
      └───────────────────┘    └─────────────────┘

## Migration Checklist & Status

**Remove Simulation Code**: Deleted simulation engine source files
(`simulation.R`, `sim_sweeps.R`, `simulation_params.xlsx`).
`sim_parameters.R` was repurposed (var_map validation, scenario grids)
and renamed to `R/var_map.R` to reflect its actual contents.

**Retire Legacy Pipeline**: Moved `_targets.R`, `_targets.yaml`, and
`run_simulation.R` from the repo root into `analysis/` (already
`.Rbuildignore`d). The `mlpscore_pipeline/` directory in the pslongSim
repo is the single orchestration point; MLPScore itself has **no
dependency on pslongSim** (not even Suggests).

**Slim Imports**: Demoted `shiny`, `bslib`, `gt`, `readxl`, and `knitr`
from Imports to Suggests.
[`run_app()`](https://jkylearmstrong.github.io/ML-PScore/reference/run_app.md)
guards shiny/bslib with
[`requireNamespace()`](https://rdrr.io/r/base/ns-load.html);
gt/readxl/knitr are used only in tests and vignettes.

**Refactor Vignette**: Updated `vignettes/mlpscore-tutorial.Rmd` to use
a pre-compiled dataset.

**Refactor Unit Tests**: Cleared tests of legacy simulation
dependencies, replacing with mock helpers in
`tests/testthat/helper-data.R`.

**Verification**: Verified that 100% of the 394 tests in the package
pass successfully with zero errors.
