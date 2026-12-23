#' MLPScore: Machine Learning for Propensity Score Analysis
#'
#' The MLPScore package provides a comprehensive set of tools for running propensity
#' score analysis, causal inference, and simulations for longitudinal clinical trials
#' using machine learning methods.
#'
#' @section Package options and environment variables:
#' \describe{
#'   \item{\code{MLPScore.test_mode}}{Option to enable package-wide fast test mode.
#'     If set to \code{TRUE}, the number of boosting iterations and random forest trees
#'     is drastically reduced for speed. Defaults to \code{FALSE}.}
#'   \item{\code{MLPSCORE_TEST_MODE}}{Environment variable corresponding to the test mode option.
#'     If set to \code{"true"}, enables fast test mode. Defaults to \code{""}.}
#'   \item{\code{MLPSCORE_VALUE_COL}}{Environment variable defining the active value column
#'     for reading Excel simulation parameters.}
#'   \item{\code{MLPSCORE_NO_CREW}}{Environment variable to disable the parallel \pkg{crew} controller.
#'     If set to \code{"1"} or any non-empty string, \pkg{targets} will run sequentially
#'     instead of spawning background parallel processes, bypassing potential socket issues on Windows.}
#' }
#'
#' @keywords internal
#' @importFrom stats as.formula binomial predict quantile setNames var model.matrix residuals vcov coef sd formula rnorm runif rbinom rbeta na.omit qt
#' @importFrom rlang := %||% .data
#' @importFrom magrittr %>%
#' @importFrom ranger ranger
#' @importFrom xgboost xgb.train
#' @importFrom tidyr pivot_longer
#' @importFrom MASS mvrnorm
#' @importFrom dplyr select mutate
#' @importFrom ggplot2 ggplot aes geom_point geom_errorbar geom_vline geom_hline geom_line geom_col geom_density facet_wrap vars scale_color_manual scale_fill_manual labs theme_minimal theme_void annotate ggsave coord_cartesian position_dodge geom_abline
#' @importFrom generics tidy glance augment
#' @importFrom future plan
"_PACKAGE"
