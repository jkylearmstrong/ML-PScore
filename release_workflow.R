#!/usr/bin/env Rscript
# MLPScore Release Workflow
# Run: Rscript release_workflow.R          (prints the checklist)
# Run: Rscript release_workflow.R --run    (executes the automatable steps)

args <- commandArgs(trailingOnly = TRUE)
run_mode <- "--run" %in% args

desc <- read.dcf("DESCRIPTION")
current_version <- desc[1, "Version"]
cat("\n========== MLPSCORE 10-STEP RELEASE WORKFLOW ==========\n")
cat("Current version:", current_version, "\n\n")

step <- function(n, title, actions, run = NULL) {
    cat(sprintf("STEP %d: %s\n------\n", n, title))
    for (a in actions) {
        cat("  [ ]", a, "\n")
    }
    cat("\n")
    if (run_mode && !is.null(run)) run()
}

step(
    1,
    "Code changes + manual verification",
    c(
        "Make code changes",
        "Manual check: pkgload::load_all(); smoke-test key functions",
        "git status / git diff review"
    )
)

step(
    2,
    "Add/update tests",
    c(
        "Add tests for new functions (see tests/testthat/)",
        "devtools::test()",
        "Coverage: covr::package_coverage()"
    ),
    run = function() devtools::test()
)

step(
    3,
    "Run full test suite",
    c(
        "devtools::check() — fix all ERRORS/WARNINGS/NOTEs"
    )
)

step(
    4,
    "Update NEWS & README.Rmd",
    c(
        "Edit NEWS.md",
        "Edit README.Rmd",
        "Render: quarto::quarto_render('README.Rmd') or rmarkdown::render('README.Rmd')"
    ),
    run = function() {
        if (requireNamespace("quarto", quietly = TRUE)) {
            tryCatch(quarto::quarto_render("README.Rmd"), error = function(e) {
                rmarkdown::render("README.Rmd")
            })
        } else {
            rmarkdown::render("README.Rmd")
        }
    }
)

step(
    5,
    "Update version",
    c(
        sprintf(
            "Current: %s — bump in DESCRIPTION (patch/minor/major)",
            current_version
        )
    )
)

step(
    6,
    "Document + pkgdown",
    c(
        "devtools::document()",
        "pkgdown::build_site()"
    ),
    run = function() {
        devtools::document()
        pkgdown::build_site()
    }
)

step(
    7,
    "Build + run checks",
    c(
        "devtools::check(remote = TRUE, manual = TRUE)",
        "devtools::build(); R CMD INSTALL <tarball>"
    )
)

step(
    8,
    "Commit",
    c(
        "git add <changed files> && git commit"
    )
)

step(
    9,
    "Tag (if releasing)",
    c(
        sprintf(
            "git tag -a v%s -m 'Release version %s'",
            current_version,
            current_version
        )
    )
)

step(
    10,
    "Push + push tags",
    c(
        "git push origin master",
        "git push origin --tags",
        "Verify: https://github.com/jkylearmstrong/ML-PScore/releases"
    )
)

cat("========== RELEASE WORKFLOW COMPLETE ==========\n\n")
