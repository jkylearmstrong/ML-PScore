# app.R
# Interactive Shiny Dashboard for ML-PScore analysis on the synthetic adherence_trial dataset
library(shiny)
library(bslib)
library(dplyr)
library(ggplot2)
library(MLPScore)

# Load data from the package
data("adherence_trial", package = "MLPScore", envir = environment())

covars <- c(
    "age",
    "gender",
    "YearsSinceDiagnosis",
    "SeverityScore",
    "FunctionScore"
)
dat_clean <- adherence_trial %>%
    dplyr::filter(stats::complete.cases(dplyr::across(dplyr::all_of(
        covars
    )))) %>%
    dplyr::mutate(
        Treatment_Arm = as.factor(Treatment_Arm),
        gender = as.factor(gender)
    )

# Define custom styling for a premium look
custom_theme <- bs_theme(
    version = 5,
    bootswatch = "cosmo",
    primary = "#005f73",
    secondary = "#0a9396",
    success = "#94d2bd",
    info = "#e9d8a6",
    warning = "#ee9b00",
    danger = "#ca6702",
    base_font = font_google("Outfit"),
    heading_font = font_google("Outfit")
)

ui <- page_sidebar(
    theme = custom_theme,
    title = "ML-PScore Interactive Analysis Dashboard",

    sidebar = sidebar(
        title = "Analysis Configuration",
        width = 320,

        selectInput(
            "outcome",
            "Select Outcome Variable:",
            choices = c("TakingAdherence", "TimingAdherence", "Response"),
            selected = "TakingAdherence"
        ),

        selectInput(
            "adherence",
            "Select Adherence Measure:",
            choices = c("TakingAdherence", "TimingAdherence"),
            selected = "TakingAdherence"
        ),

        sliderInput(
            "threshold",
            "Compliance Threshold (%):",
            min = 50,
            max = 95,
            value = 80,
            step = 5
        ),

        selectInput(
            "level",
            "Analysis Level:",
            choices = c(
                "Observation-level (obs)" = "obs",
                "Patient-level (pt)" = "pt"
            ),
            selected = "obs"
        ),

        checkboxGroupInput(
            "models",
            "Select Models to Fit:",
            choices = c(
                "Logistic Regression (GLM)" = "PS_glm",
                "Baseline GLM" = "PS_baseline",
                "Gradient Boosting (GBM)" = "PS_gbm",
                "XGBoost" = "PS_xgb",
                "Random Forest" = "PS_rf",
                "Twang (GBM ATE)" = "PS_twang"
            ),
            selected = c("PS_glm", "PS_xgb", "PS_rf")
        ),

        actionButton(
            "run",
            "Run Analysis",
            class = "btn-primary w-100 mt-3",
            icon = icon("play")
        ),

        hr(),
        markdown(
            "**Note on computation:** Slower models like `Twang` and `GBM` fit hundreds/thousands of trees. 
      Press **Run Analysis** to execute the models when changes are made."
        )
    ),

    # Main page layout
    layout_column_wrap(
        width = 1,

        # Value boxes for quick statistics
        layout_column_wrap(
            width = 1 / 3,
            value_box(
                title = "Total Patients / Visits",
                value = textOutput("n_obs"),
                showcase = icon("users"),
                theme = "primary"
            ),
            value_box(
                title = "Overall Compliance Rate",
                value = textOutput("comp_rate"),
                showcase = icon("chart-pie"),
                theme = "info"
            ),
            value_box(
                title = "Treatment Group Size",
                value = textOutput("trt_size"),
                showcase = icon("vials"),
                theme = "secondary"
            )
        ),

        # Results layout
        layout_column_wrap(
            width = 1 / 2,

            card(
                card_header(
                    class = "bg-primary text-white",
                    "Treatment Effect Estimates"
                ),
                card_body(
                    markdown(
                        "Estimates represent the effect of being randomized to `Treatment_Arm = I` (vs `C`) over time, adjusting for adherence using the selected models."
                    ),
                    tableOutput("results_table")
                )
            ),

            card(
                card_header(
                    class = "bg-primary text-white",
                    "Covariate Balance (Love Plot)"
                ),
                card_body(
                    markdown(
                        "Evaluates standardized mean difference (SMD). Ideally, SMDs should be within **[-0.1, 0.1]** (red dotted lines) indicating well-balanced groups."
                    ),
                    plotOutput("love_plot")
                )
            )
        ),

        card(
            card_header(
                class = "bg-primary text-white",
                "Propensity Score Density Overlap"
            ),
            card_body(
                markdown(
                    "Verifies the positivity assumption. Strong overlap between curves indicates that both compliant and non-compliant groups cover similar covariate regions."
                ),
                plotOutput("overlap_plot", height = "350px")
            )
        )
    )
)

server <- function(input, output, session) {
    # Initial/reactive data preparation
    prepared_data <- reactive({
        dat_clean %>%
            dplyr::mutate(
                adherence_scaled = !!sym(input$adherence) / 100,
                Compliant = factor(
                    as.integer(adherence_scaled >= (input$threshold / 100)),
                    levels = c(0, 1)
                )
            )
    })

    # Basic descriptors (update instantly on input change)
    output$n_obs <- renderText({
        nrow(prepared_data())
    })

    output$comp_rate <- renderText({
        rate <- mean(as.numeric(as.character(prepared_data()$Compliant)))
        sprintf("%.1f%%", rate * 100)
    })

    output$trt_size <- renderText({
        tbl <- table(prepared_data()$Treatment_Arm)
        sprintf("C: %d | I: %d", tbl["C"], tbl["I"])
    })

    # Model execution triggered by button
    results_data <- eventReactive(
        input$run,
        {
            # Show loading progress bar
            withProgress(
                message = 'Fitting Propensity Score Models...',
                value = 0.1,
                {
                    dat_sc <- prepared_data()

                    v_map <- default_var_map(
                        id = "id",
                        visit = "visit_month",
                        treatment = "Treatment_Arm",
                        outcome = input$outcome,
                        adherence = "adherence_scaled",
                        matching_features = covars
                    )

                    incProgress(0.2, detail = "Estimating Propensity Scores...")
                    weighted_data <- estimate_ps_and_weights(
                        dat_sc,
                        level = input$level,
                        var_map = v_map,
                        compliance_threshold = input$threshold / 100
                    )

                    incProgress(0.4, detail = "Constructing Populations...")
                    pops <- get_comparison_populations(
                        weighted_data,
                        var_map = v_map,
                        threshold_pt = input$threshold / 100,
                        threshold_obs = input$threshold / 100
                    )

                    incProgress(0.6, detail = "Extracting Treatment Effects...")
                    results <- summarize_comparisons(
                        weighted_data,
                        pops,
                        level = input$level,
                        var_map = v_map
                    )

                    incProgress(0.8, detail = "Generating Diagnostics...")
                    diag <- calculate_ps_diagnostics(
                        weighted_data,
                        var_map = v_map
                    )

                    incProgress(1.0, detail = "Finished!")

                    list(
                        weighted = weighted_data,
                        results = results,
                        diagnostics = diag,
                        var_map = v_map
                    )
                }
            )
        },
        ignoreNULL = FALSE
    ) # Run once on start

    # Results Table output
    output$results_table <- renderTable(
        {
            res <- results_data()$results

            # Filter to selected models, plus ITT and Naive
            allowed_methods <- c("ITT", "Naive_unweighted", input$models)

            res %>%
                dplyr::filter(Method %in% allowed_methods) %>%
                dplyr::select(
                    Method,
                    Term,
                    Estimate,
                    StdError,
                    Statistic,
                    StatName
                ) %>%
                dplyr::mutate(
                    Estimate = round(Estimate, 4),
                    StdError = round(StdError, 4),
                    Statistic = round(Statistic, 4)
                )
        },
        striped = TRUE,
        hover = TRUE,
        bordered = TRUE
    )

    # Love plot
    output$love_plot <- renderPlot({
        diag <- results_data()$diagnostics

        # Filter SMD table to selected models
        allowed_cols <- c(
            "Variable",
            "Unweighted",
            gsub("PS_", "w_", input$models)
        )
        allowed_cols <- intersect(allowed_cols, names(diag$SMD))

        df_smd <- diag$SMD %>%
            dplyr::select(dplyr::all_of(allowed_cols)) %>%
            tidyr::pivot_longer(
                cols = -Variable,
                names_to = "Method",
                values_to = "SMD"
            )

        ggplot(df_smd, aes(x = SMD, y = Variable, color = Method)) +
            geom_point(size = 3) +
            geom_vline(xintercept = 0, linetype = "dashed") +
            geom_vline(
                xintercept = c(-0.1, 0.1),
                linetype = "dotted",
                color = "red",
                linewidth = 0.8
            ) +
            theme_minimal(base_size = 14) +
            labs(
                title = "Covariate Balance (SMD)",
                x = "Standardized Mean Difference",
                y = ""
            ) +
            theme(legend.position = "bottom")
    })

    # Overlap plot
    output$overlap_plot <- renderPlot({
        diag <- results_data()$diagnostics

        # Filter density to selected models
        allowed_methods <- gsub("PS_", "ps_", input$models)

        df_overlap <- diag$Overlap %>%
            dplyr::filter(Method %in% allowed_methods) %>%
            dplyr::mutate(Method = gsub("ps_", "PS Model: ", Method))

        ggplot(df_overlap, aes(x = PS, fill = factor(Compliant))) +
            geom_density(alpha = 0.4) +
            facet_wrap(~Method, scales = "free_y") +
            theme_minimal(base_size = 14) +
            labs(x = "Propensity Score", y = "Density", fill = "Compliant") +
            theme(legend.position = "bottom")
    })
}

shinyApp(ui, server)
