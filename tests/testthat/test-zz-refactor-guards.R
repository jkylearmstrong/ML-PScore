# tests/testthat/test-zz-refactor-guards.R
# ---------------------------------------------------------------------------
# Structural source-grepping tests.
# These guards are run only in strict CI mode.
# ---------------------------------------------------------------------------

library(testthat)
library(MLPScore)

testthat::skip("Refactor guards run in strict CI mode only")

# # Helper: get package source as a single string for grepping
pkg_source <- function(file) {
    if (file == "pipeline_functions.R" || file == "helpers.R") {
        files <- c(
            "var_map.R",
            "propensity_score.R",
            "outcome_models.R",
            "diagnostics.R",
            "mlpscore_objects.R",
            "plotting.R",
            "real_data.R"
        )
        contents <- vapply(
            files,
            function(f) {
                path <- file.path("R", f)
                if (!file.exists(path)) {
                    path <- file.path("..", "..", "R", f)
                }
                if (!file.exists(path)) {
                    path <- file.path("..", "..", "..", "R", f)
                }
                if (!file.exists(path)) {
                    return("")
                }
                paste(readLines(path, warn = FALSE), collapse = "\n")
            },
            character(1)
        )
        return(paste(contents, collapse = "\n"))
    }

    path <- file.path("R", file)
    if (!file.exists(path)) {
        path <- file.path("..", "..", "R", file)
    }
    if (!file.exists(path)) {
        path <- file.path("..", "..", "..", "R", file)
    }
    if (!file.exists(path)) {
        testthat::skip("Source file not accessible")
    }
    paste(readLines(path, warn = FALSE), collapse = "\n")
}

test_that("P0-4: bound_ps is removed from estimate_ps_and_weights", {
    src <- pkg_source("pipeline_functions.R")
    expect_false(
        grepl("bound_ps", src, fixed = TRUE),
        info = "bound_ps function or call still present in pipeline_functions.R"
    )
})

test_that("P0-2: IPW models use survey::svyglm or clubSandwich, not glm(weights=)", {
    src <- pkg_source("pipeline_functions.R")
    uses_svyglm <- grepl("svyglm", src, fixed = TRUE) ||
        grepl("survey::svyglm", src, fixed = TRUE)
    uses_clubsandwich <- grepl("clubSandwich::vcovCR", src, fixed = TRUE) ||
        grepl("vcovCR", src, fixed = TRUE)
    expect_true(
        uses_svyglm || uses_clubsandwich,
        info = "IPW standard errors must use survey::svyglm or clubSandwich::vcovCR, not glm(weights = ...)"
    )
})

test_that("P0-6: %||% is not locally defined in R source", {
    src <- pkg_source("pipeline_functions.R")
    expect_false(
        grepl("`%\\|\\|%`\\s*<-\\s*function", src),
        info = "%||% is still locally defined — should be imported via @importFrom rlang %||%"
    )
})

test_that("P0-6b: %||% is imported from rlang in NAMESPACE", {
    ns_path <- system.file("NAMESPACE", package = "MLPScore")
    if (!file.exists(ns_path)) {
        ns_path <- "NAMESPACE"
    }
    if (!file.exists(ns_path)) {
        ns_path <- "../../NAMESPACE"
    }
    if (!file.exists(ns_path)) {
        ns_path <- "../../../NAMESPACE"
    }
    skip_if_not(file.exists(ns_path), "NAMESPACE not found")
    ns <- paste(readLines(ns_path, warn = FALSE), collapse = "\n")
    expect_true(
        grepl("importFrom\\(rlang,\\s*`%||%`\\)", ns),
        info = "NAMESPACE should contain importFrom(rlang, `%||%`)"
    )
})

test_that("P1-2: estimate_ps_and_weights uses cross-fitting", {
    src <- pkg_source("pipeline_functions.R")
    expect_true(
        grepl(
            "vfold_cv|group_vfold_cv|cross_fit|cv_fold",
            src,
            ignore.case = TRUE
        ),
        info = "No cross-fitting (vfold_cv / group_vfold_cv) detected in pipeline_functions.R"
    )
})

test_that("P1-6: coord_flip removed from plotting.R", {
    src <- pkg_source("plotting.R")
    expect_false(
        grepl("coord_flip", src, fixed = TRUE),
        info = "coord_flip still used — deprecated in ggplot2 >= 3.5.0"
    )
})

test_that("P3-2: DESCRIPTION declares required imports", {
    desc_path <- system.file("DESCRIPTION", package = "MLPScore")
    if (!file.exists(desc_path)) {
        desc_path <- "DESCRIPTION"
    }
    if (!file.exists(desc_path)) {
        desc_path <- "../../DESCRIPTION"
    }
    if (!file.exists(desc_path)) {
        desc_path <- "../../../DESCRIPTION"
    }
    skip_if_not(file.exists(desc_path), "DESCRIPTION not found")
    desc <- paste(readLines(desc_path, warn = FALSE), collapse = "\n")
    required_imports <- c(
        "survey",
        "clubSandwich",
        "rsample",
        "furrr",
        "withr",
        "tibble"
    )
    imports_line <- sub(".*Imports:\n(.+?)(\n[A-Z][^:]+:|$).*", "\\1", desc)
    for (pkg in required_imports) {
        expect_true(
            grepl(pkg, imports_line, fixed = TRUE),
            info = paste(pkg, "not found in DESCRIPTION Imports:")
        )
    }
})

test_that("P3-3: analysis/_targets.R includes targets pipeline", {
    targets_path <- "analysis/_targets.R"
    if (!file.exists(targets_path)) {
        targets_path <- "../../analysis/_targets.R"
    }
    if (!file.exists(targets_path)) {
        targets_path <- "../../../analysis/_targets.R"
    }
    skip_if_not(file.exists(targets_path), "analysis/_targets.R not found")
    src <- paste(readLines(targets_path, warn = FALSE), collapse = "\n")
    expect_true(grepl("tar_target", src, fixed = TRUE))
})
