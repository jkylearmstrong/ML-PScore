# tests/testthat/test-namespace-hygiene.R
# ---------------------------------------------------------------------------
# Guards for the pslongSim/MLPScore separation (v0.9.15):
#  - heavy UI/IO packages stay in Suggests, not Imports
#  - no hard dependency on pslongSim in either direction (prevents cycles)
#  - run_app() guards its Suggests-only dependencies
# These tests are structural and run without the Suggests packages installed.
# ---------------------------------------------------------------------------

pkg_root <- function() {
    for (p in c(".", "../..", "../../..")) {
        if (file.exists(file.path(p, "DESCRIPTION"))) return(normalizePath(p))
    }
    testthat::skip("Package root not accessible")
}

read_desc_field <- function(field) {
    d <- read.dcf(file.path(pkg_root(), "DESCRIPTION"))
    if (!field %in% colnames(d)) {
        return("")
    }
    d[1, field]
}

test_that("demoted packages are in Suggests, not Imports", {
    imports <- read_desc_field("Imports")
    suggests <- read_desc_field("Suggests")
    demoted <- c("shiny", "bslib", "gt", "readxl", "knitr")
    for (pkg in demoted) {
        expect_false(
            grepl(paste0("\\b", pkg, "\\b"), imports),
            info = paste0("'", pkg, "' must not be in Imports")
        )
        expect_true(
            grepl(paste0("\\b", pkg, "\\b"), suggests),
            info = paste0("'", pkg, "' must be in Suggests")
        )
    }
})

test_that("MLPScore has zero dependency on pslongSim (prevents circular dependency)", {
    for (field in c(
        "Depends",
        "Imports",
        "Suggests",
        "LinkingTo",
        "Enhances"
    )) {
        expect_false(
            grepl("pslongSim", read_desc_field(field), ignore.case = TRUE),
            info = paste0("pslongSim found in DESCRIPTION field ", field)
        )
    }
})

test_that("meta-packages tidyverse and tidymodels are excluded from DESCRIPTION", {
    for (field in c("Imports", "Suggests")) {
        content <- read_desc_field(field)
        for (pkg in c("tidyverse", "tidymodels")) {
            expect_false(
                grepl(paste0("\\b", pkg, "\\b"), content),
                info = paste0(
                    "Meta-package '",
                    pkg,
                    "' should not be in ",
                    field
                )
            )
        }
    }
})

test_that("NAMESPACE does not import from Suggests-only packages", {
    ns <- readLines(file.path(pkg_root(), "NAMESPACE"), warn = FALSE)
    for (pkg in c("shiny", "bslib", "gt", "readxl", "knitr")) {
        expect_false(
            any(grepl(paste0("importFrom\\(", pkg, ","), ns)),
            info = paste0("NAMESPACE imports from Suggests-only '", pkg, "'")
        )
    }
})

test_that("run_app guards shiny and bslib with requireNamespace", {
    # An installed package has no R/run_app.R, so read the function itself
    src <- paste(deparse(MLPScore::run_app), collapse = "\n")
    expect_match(src, "requireNamespace")
    expect_match(src, "shiny")
    expect_match(src, "bslib")
})
