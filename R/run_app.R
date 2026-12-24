#' Run Interactive Shiny Dashboard
#'
#' Launches the interactive Shiny app for propensity score analysis on the
#' synthetic \code{\link{adherence_trial}} dataset.
#'
#' @param ... Additional arguments passed to \code{shiny::runApp}
#' @export
#' @examples
#' \dontrun{
#' run_app()
#' }
run_app <- function(...) {
    for (pkg in c("shiny", "bslib")) {
        if (!requireNamespace(pkg, quietly = TRUE)) {
            stop(
                "Package '",
                pkg,
                "' is required to run the interactive app. ",
                "Install it with install.packages(\"",
                pkg,
                "\").",
                call. = FALSE
            )
        }
    }
    app_dir <- system.file("shiny", package = "MLPScore")
    if (app_dir == "") {
        stop(
            "Could not find shiny app directory inside package. Try re-installing `MLPScore`.",
            call. = FALSE
        )
    }
    shiny::runApp(app_dir, ...)
}
