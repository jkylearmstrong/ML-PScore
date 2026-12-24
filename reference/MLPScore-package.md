# MLPScore: Machine Learning for Propensity Score Analysis

The MLPScore package provides a comprehensive set of tools for running
propensity score analysis, causal inference, and simulations for
longitudinal clinical trials using machine learning methods.

## Package options and environment variables

- `MLPScore.test_mode`:

  Option to enable package-wide fast test mode. If set to `TRUE`, the
  number of boosting iterations and random forest trees is drastically
  reduced for speed. Defaults to `FALSE`.

- `MLPSCORE_TEST_MODE`:

  Environment variable corresponding to the test mode option. If set to
  `"true"`, enables fast test mode. Defaults to `""`.

- `MLPSCORE_VALUE_COL`:

  Environment variable defining the active value column for reading
  Excel simulation parameters.

- `MLPSCORE_NO_CREW`:

  Environment variable to disable the parallel crew controller. If set
  to `"1"` or any non-empty string, targets will run sequentially
  instead of spawning background parallel processes, bypassing potential
  socket issues on Windows.

## See also

Useful links:

- <https://jkylearmstrong.github.io/ML-PScore/>

- Report bugs at <https://github.com/jkylearmstrong/ML-PScore/issues>

## Author

**Maintainer**: J Kyle Armstrong <j.kyle.armstrong@temple.edu>
