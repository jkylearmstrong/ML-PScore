test_that("read_sim_params handles default and custom columns correctly", {
    # Write a temp excel file with custom columns to test
    # Or use simulation_params.xlsx directly! Sourcing from root directory works in tests.
    xls_path <- system.file("simulation_params.xlsx", package = "MLPScore")
    # Sourcing from root directory if system.file is empty
    if (xls_path == "") {
        xls_path <- "../../simulation_params.xlsx"
    }

    if (file.exists(xls_path)) {
        # Default column (Value)
        p_default <- read_sim_params(xls_path)
        expect_equal(p_default$outcome_type, "continuous")

        # Custom column Example_Binary
        p_binary <- read_sim_params(xls_path, value_col = "Example_Binary")
        expect_equal(p_binary$outcome_type, "binary")
    }
})
