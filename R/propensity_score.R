# --- Per-model fitting helpers (extracted for testability) ---

#' @keywords internal
fit_glm_fold <- function(
    fold_train,
    fold_test,
    ps_recipe,
    ps_outcome_col,
    glm_spec
) {
    wf <- workflows::workflow() %>%
        workflows::add_recipe(ps_recipe) %>%
        workflows::add_model(glm_spec) %>%
        workflows::fit(data = fold_train)
    stats::predict(wf, fold_test, type = "prob")$.pred_1
}

#' @keywords internal
fit_baseline_fold <- function(
    fold_train,
    fold_test,
    baseline_recipe,
    ps_outcome_col,
    glm_spec
) {
    wf <- workflows::workflow() %>%
        workflows::add_recipe(baseline_recipe) %>%
        workflows::add_model(glm_spec) %>%
        workflows::fit(data = fold_train)
    stats::predict(wf, fold_test, type = "prob")$.pred_1
}

#' @keywords internal
fit_gbm_fold <- function(
    fold_train,
    fold_test,
    gbm_formula,
    gbm_ps_num_col,
    ps_outcome_col,
    n_trees
) {
    fold_train_tmp <- fold_train %>%
        dplyr::mutate(
            !!gbm_ps_num_col := as.numeric(as.character(
                !!rlang::sym(ps_outcome_col)
            ))
        )
    fold_test_tmp <- fold_test %>%
        dplyr::mutate(
            !!gbm_ps_num_col := as.numeric(as.character(
                !!rlang::sym(ps_outcome_col)
            ))
        )
    n_train_gbm <- nrow(fold_train_tmp)
    bag_frac <- if (n_train_gbm < 100) 0.9 else 0.8
    min_obs <- min(10, max(2, floor(n_train_gbm / 6)))
    gbm_fit_raw <- gbm::gbm(
        gbm_formula,
        data = fold_train_tmp,
        distribution = "bernoulli",
        n.trees = n_trees,
        interaction.depth = 4,
        shrinkage = 0.01,
        bag.fraction = bag_frac,
        n.minobsinnode = min_obs,
        verbose = FALSE
    )
    best_iter <- tryCatch(
        {
            suppressMessages(suppressWarnings(gbm::gbm.perf(
                gbm_fit_raw,
                method = "OOB",
                plot.it = FALSE
            )))
        },
        error = function(e) {
            warning(sprintf(
                "gbm.perf failed for fold (n=%d): %s. Using n.trees=%d.",
                n_train_gbm,
                conditionMessage(e),
                n_trees
            ))
            as.integer(n_trees)
        }
    )
    if (!is.numeric(best_iter) || length(best_iter) != 1 || best_iter < 1) {
        best_iter <- as.integer(n_trees)
    }
    stats::predict(
        gbm_fit_raw,
        fold_test_tmp,
        n.trees = best_iter,
        type = "response"
    )
}

#' @keywords internal
fit_xgb_fold <- function(
    fold_train,
    fold_test,
    ps_recipe,
    ps_outcome_col,
    xgb_cv_rounds,
    test_mode,
    var_map
) {
    baked <- bake_fold_data(
        ps_recipe,
        fold_train,
        fold_test,
        ps_outcome_col,
        1L
    )
    y_train <- as.numeric(as.character(baked$train[[ps_outcome_col]]))
    x_train <- as.matrix(
        baked$train %>% dplyr::select(-dplyr::all_of(ps_outcome_col))
    )
    x_test <- as.matrix(
        baked$test %>% dplyr::select(-dplyr::all_of(ps_outcome_col))
    )
    dtrain <- xgboost::xgb.DMatrix(data = x_train, label = y_train)

    if (nrow(baked$train) < 10) {
        warning(sprintf(
            "Fold has only %d training rows; skipping XGBoost inner CV, using fallback nrounds.",
            nrow(baked$train)
        ))
        best_nrounds <- if (test_mode) 2L else min(50L, xgb_cv_rounds)
    } else {
        xgb_folds <- tryCatch(
            {
                inner_splits <- rsample::group_vfold_cv(
                    fold_train,
                    group = var_map$id,
                    v = 3
                )
                lapply(inner_splits$splits, function(s) {
                    setdiff(seq_len(nrow(fold_train)), s$in_id)
                })
            },
            error = function(e) NULL
        )

        if (!is.null(xgb_folds) && length(xgb_folds) == 3) {
            cv_res <- xgboost::xgb.cv(
                params = list(objective = "binary:logistic"),
                data = dtrain,
                nrounds = xgb_cv_rounds,
                folds = xgb_folds,
                early_stopping_rounds = 10,
                verbose = FALSE
            )
        } else {
            cv_res <- xgboost::xgb.cv(
                params = list(objective = "binary:logistic"),
                data = dtrain,
                nrounds = xgb_cv_rounds,
                nfold = 3,
                early_stopping_rounds = 10,
                verbose = FALSE
            )
        }
        # xgboost < 3 stores best_iteration at the top level
        best_nrounds <- cv_res$early_stop$best_iteration %||%
            cv_res$best_iteration
        if (
            is.null(best_nrounds) ||
                length(best_nrounds) == 0 ||
                best_nrounds < 1
        ) {
            best_nrounds <- if (test_mode) 2L else 50L
        }
    }
    xgb_fit <- xgboost::xgb.train(
        params = list(objective = "binary:logistic"),
        data = dtrain,
        nrounds = best_nrounds,
        verbose = FALSE
    )
    stats::predict(xgb_fit, newdata = x_test)
}

#' @keywords internal
fit_rf_fold <- function(fold_train, fold_test, ps_recipe, rf_spec) {
    wf <- workflows::workflow() %>%
        workflows::add_recipe(ps_recipe) %>%
        workflows::add_model(rf_spec)
    fit <- workflows::fit(wf, data = fold_train)
    stats::predict(fit, fold_test, type = "prob")$.pred_1
}

#' @keywords internal
fit_twang_fold <- function(
    baked_train,
    baked_test,
    gbm_ps_num_col,
    ps_outcome_col,
    n_trees,
    fold_train,
    ps_glm_preds
) {
    twang_vars <- setdiff(colnames(baked_train), ps_outcome_col)
    twang_vars <- setdiff(twang_vars, gbm_ps_num_col)
    twang_train_df <- as.data.frame(baked_train)
    twang_train_df[[gbm_ps_num_col]] <- as.numeric(as.character(twang_train_df[[
        ps_outcome_col
    ]]))
    twang_formula <- as.formula(paste(
        gbm_ps_num_col,
        "~",
        paste(twang_vars, collapse = " + ")
    ))

    min_class_size <- min(table(as.character(fold_train[[ps_outcome_col]])))
    if (min_class_size < 10) {
        warning(sprintf(
            "Extreme class imbalance (minority class size = %d < 10). Using GLM predictions for ps_twang.",
            min_class_size
        ))
        return(ps_glm_preds)
    }
    tryCatch(
        {
            twang_fit <- suppressMessages(suppressWarnings(
                twang::ps(
                    twang_formula,
                    data = twang_train_df,
                    estimand = "ATE",
                    verbose = FALSE,
                    n.trees = n_trees
                )
            ))
            gbm::predict.gbm(
                twang_fit$gbm.obj,
                newdata = as.data.frame(baked_test),
                n.trees = twang_fit$desc$es.mean.ATE$n.trees,
                type = "response"
            )
        },
        error = function(e) {
            warning(sprintf(
                "twang::ps failed: %s. Using glm predictions for ps_twang.",
                conditionMessage(e)
            ))
            ps_glm_preds
        }
    )
}

#' @keywords internal
bake_fold_data <- function(
    recipe_obj,
    training_data,
    assessment_data,
    outcome_col,
    fold_id
) {
    prepped_recipe <- recipes::prep(
        recipe_obj,
        training = training_data,
        retain = TRUE
    )
    baked_train <- recipes::juice(prepped_recipe)
    baked_test <- recipes::bake(prepped_recipe, new_data = assessment_data)

    non_constant_cols <- vapply(
        baked_train,
        function(x) length(unique(x)) > 1,
        logical(1)
    )
    non_constant_cols[outcome_col] <- TRUE
    baked_train <- baked_train[, non_constant_cols, drop = FALSE]

    expected_cols <- colnames(baked_train)
    missing_test_cols <- setdiff(expected_cols, colnames(baked_test))
    extra_test_cols <- setdiff(colnames(baked_test), expected_cols)

    if (length(missing_test_cols) > 0 || length(extra_test_cols) > 0) {
        rlang::abort(c(
            sprintf(
                "Fold %d preprocessing produced mismatched columns after baking.",
                fold_id
            ),
            x = paste(
                "Missing in assessment data:",
                paste(missing_test_cols, collapse = ", ")
            ),
            i = paste(
                "Unexpected assessment columns:",
                paste(extra_test_cols, collapse = ", ")
            ),
            i = "Use the same prepped recipe for analysis and assessment data so factor levels map consistently across folds."
        ))
    }

    baked_test <- baked_test[, expected_cols, drop = FALSE]
    list(train = baked_train, test = baked_test)
}

# --- End per-model helpers ---
#'
#' Fits GLM, Baseline GLM, GBM, XGBoost, Random Forest, and TWANG models
#' across cross-fitting folds to estimate propensity scores.
#'
#' @param fit_dat Data frame to fit models on.
#' @param ps_outcome_col Character column name for the propensity score outcome.
#' @param ps_vars Character vector of predictor variables for the PS models.
#' @param ps_recipe Recipe object for preprocessing PS variables.
#' @param baseline_recipe Recipe object for preprocessing baseline variables (optional if \code{ps_target = "treatment"}).
#' @param control Control settings created by \code{\link{ps_control}}.
#' @param var_map Named list mapping variable names (defaults to \code{default_var_map()}).
#' @param ps_target Character; either \code{"compliance"} (legacy alias:
#'   \code{"completer"}) or \code{"treatment"}.
#' @param n_folds Deprecated optional override for \code{control$n_folds}.
#' @param is_test_mode Deprecated optional override for \code{control$test_mode}.
#'
#' @return A data frame of estimated propensity scores with columns:
#'   \code{ps_glm}, \code{ps_baseline}, \code{ps_gbm}, \code{ps_xgb}, \code{ps_rf}, and \code{ps_twang}.
#' @export
fit_ps_models_crossfit <- function(
    fit_dat,
    ps_outcome_col,
    ps_vars,
    ps_recipe,
    baseline_recipe = NULL,
    control = ps_control(),
    var_map = default_var_map(),
    ps_target = c("compliance", "completer", "treatment"),
    n_folds = NULL,
    is_test_mode = NULL
) {
    var_map <- validate_var_map(var_map)
    ps_target <- resolve_ps_target(ps_target)
    control <- resolve_ps_control(
        control,
        n_folds = n_folds,
        is_test_mode = is_test_mode
    )

    t_xgb <- control$trees$xgb
    t_rf <- control$trees$rf
    t_gbm <- control$trees$gbm
    nr_cv <- control$xgb_cv_rounds
    t_twang <- control$trees$twang
    is_test_mode <- isTRUE(control$test_mode)

    glm_spec <- parsnip::logistic_reg() %>% parsnip::set_engine("glm")

    # Optionally tune RF min_n via tune::tune_grid() on an inner CV of the full
    # training set before cross-fitting begins (control$tune_rf = TRUE).
    # The outer cross-fitting folds still estimate out-of-fold PS; tuning here
    # uses all rows so that each fold sees a reasonably stable min_n choice.
    rf_min_n_default <- if (is_test_mode) 2L else 10L
    if (isTRUE(control$tune_rf)) {
        rf_tune_grid <- dplyr::tibble(
            min_n = if (is_test_mode) c(2L, 5L) else c(2L, 5L, 10L, 20L)
        )
        rf_spec_tune <- parsnip::rand_forest(
            trees = t_rf,
            min_n = tune::tune()
        ) %>%
            parsnip::set_engine("ranger", importance = "impurity") %>%
            parsnip::set_mode("classification")
        rf_wf_tune <- workflows::workflow() %>%
            workflows::add_recipe(ps_recipe) %>%
            workflows::add_model(rf_spec_tune)
        rf_inner_splits <- tryCatch(
            rsample::group_vfold_cv(fit_dat, group = var_map$id, v = 3),
            error = function(e) rsample::vfold_cv(fit_dat, v = 3)
        )
        rf_tune_res <- tryCatch(
            {
                tune::tune_grid(
                    rf_wf_tune,
                    resamples = rf_inner_splits,
                    grid = rf_tune_grid,
                    metrics = yardstick::metric_set(yardstick::roc_auc)
                )
            },
            error = function(e) {
                rlang::warn(c(
                    sprintf(
                        "RF min_n tuning failed; using default min_n = %d.",
                        rf_min_n_default
                    ),
                    x = conditionMessage(e),
                    i = paste0(
                        "This can happen when the inner CV folds have too few observations. ",
                        "Consider increasing num_patients or reducing n_folds. ",
                        "The default min_n will be used - results are still valid."
                    )
                ))
                NULL
            }
        )
        rf_min_n <- if (!is.null(rf_tune_res)) {
            tryCatch(
                as.integer(
                    tune::select_best(rf_tune_res, metric = "roc_auc")$min_n
                ),
                error = function(e) rf_min_n_default
            )
        } else {
            rf_min_n_default
        }
    } else {
        rf_min_n <- rf_min_n_default
    }

    rf_spec <- parsnip::rand_forest(trees = t_rf, min_n = rf_min_n) %>%
        parsnip::set_engine("ranger", importance = "impurity") %>%
        parsnip::set_mode("classification")

    n_folds <- as.integer(control$n_folds)
    if (is.na(n_folds) || length(n_folds) != 1 || n_folds <= 1) {
        stop("n_folds must be an integer greater than 1.")
    }
    n_patients <- length(unique(fit_dat[[var_map$id]]))
    min_patients_per_fold <- ceiling(n_patients / n_folds)
    if (min_patients_per_fold < 6) {
        warning(sprintf(
            "n_folds=%d with n_patients=%d gives <=5 patients per fold. XGBoost inner CV may fail. Reducing n_folds to %d.",
            n_folds,
            n_patients,
            max(2, floor(n_patients / 6))
        ))
        n_folds <- max(2, floor(n_patients / 6))
    }
    n_folds <- min(n_folds, n_patients)
    if (n_folds <= 1) {
        stop("Cross-fitting requires at least 2 unique patient IDs.")
    }

    cv_splits <- rsample::group_vfold_cv(
        fit_dat,
        group = var_map$id,
        v = n_folds
    )

    ps_glm_vec <- rep(NA_real_, nrow(fit_dat))
    ps_baseline_vec <- rep(NA_real_, nrow(fit_dat))
    ps_gbm_vec <- rep(NA_real_, nrow(fit_dat))
    ps_xgb_vec <- rep(NA_real_, nrow(fit_dat))
    ps_rf_vec <- rep(NA_real_, nrow(fit_dat))
    ps_twang_vec <- rep(NA_real_, nrow(fit_dat))
    fold_id_vec <- rep(NA_integer_, nrow(fit_dat))

    has_oracle <- !is.null(control$oracle_vars) &&
        length(control$oracle_vars) > 0
    if (has_oracle) {
        oracle_vars <- control$oracle_vars
        if (inherits(oracle_vars, "formula")) {
            oracle_formula <- stats::update(
                oracle_vars,
                paste(ps_outcome_col, "~ .")
            )
        } else {
            oracle_formula <- as.formula(paste(
                ps_outcome_col,
                "~",
                paste(oracle_vars, collapse = " + ")
            ))
        }
        oracle_recipe <- recipes::recipe(oracle_formula, data = fit_dat) %>%
            recipes::step_unknown(
                recipes::all_nominal_predictors(),
                -recipes::all_outcomes()
            ) %>%
            recipes::step_novel(
                recipes::all_nominal_predictors(),
                -recipes::all_outcomes()
            ) %>%
            recipes::step_dummy(
                recipes::all_nominal_predictors(),
                -recipes::all_outcomes()
            ) %>%
            recipes::step_zv(recipes::all_predictors())
        ps_oracle_vec <- rep(NA_real_, nrow(fit_dat))
    }

    gbm_ps_num_col <- "..mlpscore_ps_outcome_num"
    gbm_formula <- as.formula(paste(
        gbm_ps_num_col,
        "~",
        paste(ps_vars, collapse = " + ")
    ))

    for (k in seq_len(nrow(cv_splits))) {
        tryCatch(
            {
                fold_train <- rsample::analysis(cv_splits$splits[[k]])
                fold_test <- rsample::assessment(cv_splits$splits[[k]])
                test_indices <- rsample::complement(cv_splits$splits[[k]])
                if (length(test_indices) == 0) {
                    next
                }
                fold_id_vec[test_indices] <- as.integer(k)
                if (length(unique(fold_train[[ps_outcome_col]])) < 2) {
                    p_mean <- mean(
                        as.numeric(as.character(fold_train[[ps_outcome_col]])),
                        na.rm = TRUE
                    )
                    ps_glm_vec[test_indices] <- p_mean
                    ps_baseline_vec[test_indices] <- p_mean
                    ps_gbm_vec[test_indices] <- p_mean
                    ps_xgb_vec[test_indices] <- p_mean
                    ps_rf_vec[test_indices] <- p_mean
                    ps_twang_vec[test_indices] <- p_mean
                    if (has_oracle) {
                        ps_oracle_vec[test_indices] <- p_mean
                    }
                    next
                }

                ps_glm_vec[test_indices] <- fit_glm_fold(
                    fold_train,
                    fold_test,
                    ps_recipe,
                    ps_outcome_col,
                    glm_spec
                )
                if (has_oracle) {
                    ps_oracle_vec[test_indices] <- fit_glm_fold(
                        fold_train,
                        fold_test,
                        oracle_recipe,
                        ps_outcome_col,
                        glm_spec
                    )
                }

                if (ps_target == "treatment") {
                    ps_baseline_vec[test_indices] <- ps_glm_vec[test_indices]
                } else {
                    ps_baseline_vec[test_indices] <- fit_baseline_fold(
                        fold_train,
                        fold_test,
                        baseline_recipe,
                        ps_outcome_col,
                        glm_spec
                    )
                }

                ps_gbm_vec[test_indices] <- fit_gbm_fold(
                    fold_train,
                    fold_test,
                    gbm_formula,
                    gbm_ps_num_col,
                    ps_outcome_col,
                    t_gbm
                )

                ps_xgb_vec[test_indices] <- fit_xgb_fold(
                    fold_train,
                    fold_test,
                    ps_recipe,
                    ps_outcome_col,
                    nr_cv,
                    is_test_mode,
                    var_map
                )

                ps_rf_vec[test_indices] <- fit_rf_fold(
                    fold_train,
                    fold_test,
                    ps_recipe,
                    rf_spec
                )

                baked_fold <- bake_fold_data(
                    ps_recipe,
                    fold_train,
                    fold_test,
                    ps_outcome_col,
                    k
                )
                ps_twang_vec[test_indices] <- fit_twang_fold(
                    baked_fold$train,
                    baked_fold$test,
                    gbm_ps_num_col,
                    ps_outcome_col,
                    t_twang,
                    fold_train,
                    ps_glm_vec[test_indices]
                )
            },
            error = function(e) {
                warning(sprintf("Fold %d failed: %s", k, conditionMessage(e)))
            }
        )
    }

    if (
        any(vapply(
            list(
                ps_glm_vec,
                ps_baseline_vec,
                ps_gbm_vec,
                ps_xgb_vec,
                ps_rf_vec,
                ps_twang_vec
            ),
            anyNA,
            logical(1)
        ))
    ) {
        p_mean <- mean(
            as.numeric(as.character(fit_dat[[ps_outcome_col]])),
            na.rm = TRUE
        )
        n_missing <- sum(
            !stats::complete.cases(
                ps_glm_vec,
                ps_baseline_vec,
                ps_gbm_vec,
                ps_xgb_vec,
                ps_rf_vec,
                ps_twang_vec
            )
        )
        rlang::warn(c(
            sprintf(
                "Propensity scores could not be estimated for %d of %d rows; the overall mean (%.3f) is used instead.",
                n_missing,
                nrow(fit_dat),
                p_mean
            ),
            x = "Those rows are not adjusted for covariates, so estimates that use these scores may be biased.",
            i = "Check the covariates in var_map for missing values, and see any warnings about failed folds."
        ))
        ps_vecs <- list(
            ps_glm = ps_glm_vec,
            ps_baseline = ps_baseline_vec,
            ps_gbm = ps_gbm_vec,
            ps_xgb = ps_xgb_vec,
            ps_rf = ps_rf_vec,
            ps_twang = ps_twang_vec
        )
        ps_vecs <- lapply(ps_vecs, function(x) {
            x[is.na(x)] <- p_mean
            x
        })
        ps_glm_vec <- ps_vecs$ps_glm
        ps_baseline_vec <- ps_vecs$ps_baseline
        ps_gbm_vec <- ps_vecs$ps_gbm
        ps_xgb_vec <- ps_vecs$ps_xgb
        ps_rf_vec <- ps_vecs$ps_rf
        ps_twang_vec <- ps_vecs$ps_twang
        if (has_oracle && anyNA(ps_oracle_vec)) {
            ps_oracle_vec[is.na(ps_oracle_vec)] <- p_mean
        }
    }

    res_df <- tibble::tibble(
        ps_glm = ps_glm_vec,
        ps_baseline = ps_baseline_vec,
        ps_gbm = ps_gbm_vec,
        ps_xgb = ps_xgb_vec,
        ps_rf = ps_rf_vec,
        ps_twang = ps_twang_vec,
        .co_fold = fold_id_vec
    )
    if (has_oracle) {
        res_df$ps_oracle <- ps_oracle_vec
    }
    attr(res_df, "rf_min_n") <- rf_min_n
    res_df
}

#' Fit PS models and calculate weights
#'
#' @param dat data.frame containing simulated longitudinal data
#' @param level character code, either "obs" for observation-level or "pt" for patient-level
#' @param stabilize boolean, whether to stabilize weights by marginal probability
#' @param var_map list, a mapping of database columns (defaults to default_var_map())
#' @param compliance_threshold numeric value (0 to 1) representing the compliance threshold. Defaults to 0.8.
#' @param seed integer seed for reproducibility. Defaults to 12345.
#' @param ps_target character, the outcome used for propensity score estimation.
#'   \code{"compliance"} (default; legacy alias \code{"completer"}) models the
#'   probability of entering the adherence-defined analysis subset given
#'   treatment and covariates.
#'   \code{"treatment"} models the probability of receiving a given treatment
#'   (standard IPTW), and requires exactly 2 treatment levels. The \code{Compliant}
#'   column is always computed and included in the output for use in
#'   \code{get_comparison_populations()}.
#' @param control Control settings created by \code{\link{ps_control}}.
#' @param n_folds Deprecated optional override for \code{control$n_folds}.
#' @param ps_clip_bounds Deprecated optional override for \code{control$ps_clip_bounds}.
#' @param trees_xgb Deprecated optional override for \code{control$trees$xgb}.
#' @param trees_rf Deprecated optional override for \code{control$trees$rf}.
#' @param trees_gbm Deprecated optional override for \code{control$trees$gbm}.
#' @param nrounds_cv Deprecated optional override for \code{control$xgb_cv_rounds}.
#' @param trees_twang Deprecated optional override for \code{control$trees$twang}.
#' @param low_threshold Deprecated optional override for \code{control$low_threshold}.
#' @param high_threshold Deprecated optional override for \code{control$high_threshold}.
#' @param known_allocation Deprecated optional override for \code{control$known_allocation}.
#' @param compliance_visits Optional vector of visits used to decide whether a
#'   patient is adherent when \code{level = "pt"}. If not supplied, uses every
#'   visit except the first, the same rule as
#'   \code{\link{get_comparison_populations}}. Patients with no adherence data in
#'   these visits count as non-adherent.
#'
#' @details With \code{level = "pt"}, the \code{Compliant} column in the output
#'   holds the patient-level indicator that the propensity scores model, repeated
#'   on each of the patient's rows. With \code{level = "obs"} it is the
#'   visit-level column supplied in \code{dat}, which should equal
#'   \code{Adherence >= compliance_threshold}.
#'
#'   With \code{ps_target = "treatment"}, the scores are the probability of the
#'   second level of the treatment factor. The weights balance the arms in the
#'   full cohort and do not correct for selection into adherence.
#'
#' @return Augmented data frame with propensity scores and weights
#' @examples
#' set.seed(1)
#' dat <- data.frame(
#'   PatientID = paste0("P", rep(1:10, each = 2)),
#'   VisitNumber = rep(1:2, 10),
#'   Treatment = factor(rep(c("Treatment_1", "Treatment_2"), 10)),
#'   Age = rnorm(20, 50, 10),
#'   DiseaseSeverity = runif(20, 1, 10),
#'   ComorbidityIndex = rpois(20, 1),
#'   ConcurrentMedication = rbinom(20, 1, 0.3),
#'   SymptomScore = rnorm(20, 10, 3),
#'   Adherence = runif(20, 0.4, 1),
#'   Outcome = rnorm(20, 10, 2)
#' )
#' dat$Compliant <- factor(as.integer(dat$Adherence >= 0.8), levels = c(0, 1))
#' weighted <- estimate_ps_and_weights(dat, level = "obs", seed = 3)
#' head(weighted)
#'
#' # Example showing Random Forest detecting non-linear XOR interactions
#' # which logistic regression (GLM) fails to capture:
#' set.seed(42)
#' n_pat <- 200
#' x1 <- rnorm(n_pat)
#' x2 <- rnorm(n_pat)
#' p_true <- 1 / (1 + exp(-3.0 * (x1 * x2)))
#' comp <- rbinom(n_pat, 1, p_true)
#' df_xor <- data.frame(
#'   ID = paste0("P", 1:n_pat), Visit = 1, Trt = "A",
#'   X1 = x1, X2 = x2, Compliant = factor(comp, levels = c(0, 1)),
#'   Adherence = comp, Outcome = rnorm(n_pat)
#' )
#' v_map <- default_var_map(
#'   id = "ID", visit = "Visit", treatment = "Trt",
#'   outcome = "Outcome", adherence = "Adherence",
#'   matching_features = c("X1", "X2")
#' )
#' weighted_xor <- estimate_ps_and_weights(
#'   df_xor, level = "pt", var_map = v_map,
#'   control = ps_control(n_folds = 2, test_mode = TRUE), seed = 42
#' )
#' # Check ROC-AUC (Random Forest detects the interaction, GLM fails)
#' cal_glm <- get_calibration_data(weighted_xor, "ps_glm", var_map = v_map)
#' cal_rf  <- get_calibration_data(weighted_xor, "ps_rf", var_map = v_map)
#' attr(cal_glm, "roc_auc")
#' attr(cal_rf, "roc_auc")
#' @export
estimate_ps_and_weights <- function(
    dat,
    level = c("obs", "pt"),
    stabilize = TRUE,
    var_map = default_var_map(),
    compliance_threshold = 0.8,
    seed = 12345,
    ps_target = c("compliance", "completer", "treatment"),
    control = NULL,
    n_folds = NULL,
    ps_clip_bounds = NULL,
    trees_xgb = NULL,
    trees_rf = NULL,
    trees_gbm = NULL,
    nrounds_cv = NULL,
    trees_twang = NULL,
    low_threshold = 0.05,
    high_threshold = 0.95,
    known_allocation = NULL,
    compliance_visits = NULL
) {
    var_map <- validate_var_map(var_map)
    level <- match.arg(level)
    ps_target <- resolve_ps_target(ps_target)
    control <- resolve_ps_control(
        control = control,
        n_folds = n_folds,
        ps_clip_bounds = ps_clip_bounds,
        low_threshold = low_threshold,
        high_threshold = high_threshold,
        trees_xgb = trees_xgb,
        trees_rf = trees_rf,
        trees_gbm = trees_gbm,
        nrounds_cv = nrounds_cv,
        trees_twang = trees_twang,
        known_allocation = known_allocation
    )
    if (is.null(dat) || nrow(dat) == 0) {
        return(dat)
    }

    if (!is.data.frame(dat)) {
        stop("dat must be a data.frame.")
    }
    if (!(var_map$id %in% names(dat))) {
        stop("Column '", var_map$id, "' (var_map$id) not found in input data.")
    }
    if (any(is.na(dat[[var_map$id]]))) {
        stop("var_map$id must not contain missing values.")
    }
    if (level == "obs" && anyDuplicated(dat[[var_map$id]]) == 0) {
        stop(
            "var_map$id must identify patients across repeated observations when level = 'obs'."
        )
    }
    ps_clip_bounds <- control$ps_clip_bounds

    .mlpscore_internal_cols <- c(
        "..mlpscore_ps_outcome_num",
        "..mlpscore_trt_binary",
        "..mlpscore_trt_num",
        "..mlpscore_comp_num",
        "..mlpscore_adh_num"
    )
    collisions <- intersect(.mlpscore_internal_cols, names(dat))
    if (length(collisions) > 0) {
        stop(
            "Input data contains column name(s) reserved for internal use: ",
            paste(collisions, collapse = ", "),
            ". Please rename these columns before calling this function."
        )
    }

    ps_methods <- c("glm", "baseline", "gbm", "xgb", "rf", "twang", "oracle")

    if (level == "pt" && var_map$visit %in% names(dat)) {
        compliance_visits <- compliance_visits %||%
            default_compliance_visits(dat[[var_map$visit]])
    } else {
        compliance_visits <- NULL
    }

    run_estimate <- function() {
        outcome_type_label <- attr(dat, "outcome_type") %||%
            if (isTRUE(infer_outcome_type(dat, var_map))) {
                "binary"
            } else {
                "continuous"
            }
        compliant_col <- var_map[["compliant"]] %||% "Compliant"
        if (!(compliant_col %in% names(dat))) {
            stop(sprintf(
                "Compliance column '%s' (var_map$compliant) not found in dat. Available: %s",
                compliant_col,
                paste(names(dat), collapse = ", ")
            ))
        }

        coerce_binary01 <- function(x, label) {
            if (is.logical(x)) {
                out <- as.integer(x)
            } else if (is.numeric(x) || is.integer(x)) {
                out <- suppressWarnings(as.numeric(x))
                if (any(!is.na(out) & !out %in% c(0, 1))) {
                    stop(label, " must contain values coercible to 0/1.")
                }
                out <- as.integer(out)
            } else {
                x_chr <- trimws(as.character(x))
                vals <- unique(x_chr[!is.na(x_chr)])
                if (length(vals) == 0) {
                    stop(label, " must contain at least one non-missing value.")
                }
                if (all(vals %in% c("0", "1"))) {
                    out <- as.integer(x_chr)
                } else if (all(toupper(vals) %in% c("TRUE", "FALSE"))) {
                    out <- as.integer(as.logical(toupper(x_chr)))
                } else {
                    stop(
                        label,
                        " must contain values coercible to 0/1. Found: ",
                        paste(vals, collapse = ", ")
                    )
                }
            }
            if (all(is.na(out))) {
                stop(label, " is entirely NA after coercion to 0/1.")
            }
            factor(out, levels = c(0, 1))
        }

        # Scores from an earlier run would clash with the new columns
        dat <- dat %>%
            dplyr::select(
                -dplyr::any_of(c(
                    paste0("ps_", ps_methods),
                    paste0("w_", ps_methods),
                    "p_marg",
                    ".co_fold"
                ))
            )

        dat[[compliant_col]] <- coerce_binary01(
            dat[[compliant_col]],
            paste0("Compliance column '", compliant_col, "'")
        )
        dat[[var_map$treatment]] <- factor(dat[[var_map$treatment]])
        if ("GenderRef" %in% names(dat)) {
            dat$GenderRef <- factor(dat$GenderRef)
        }
        if ("GenderMale" %in% names(dat)) {
            dat$GenderMale <- factor(dat$GenderMale)
        }

        if (level == "pt") {
            if (var_map$visit %in% var_map$matching_features) {
                warning(
                    "var_map$visit ('",
                    var_map$visit,
                    "') is in matching_features but will be dropped when aggregating to patient level (level='pt')."
                )
            }
            matching_feats_pt <- intersect(
                var_map$matching_features,
                names(dat)
            )
            ordered_dat <- if (var_map$visit %in% names(dat)) {
                dat %>%
                    dplyr::arrange(
                        !!rlang::sym(var_map$id),
                        !!rlang::sym(var_map$visit)
                    )
            } else {
                dat %>% dplyr::arrange(!!rlang::sym(var_map$id))
            }
            train_dat <- ordered_dat %>%
                dplyr::group_by(!!rlang::sym(var_map$id)) %>%
                dplyr::summarize(
                    !!rlang::sym(var_map$treatment) := dplyr::first(
                        !!rlang::sym(var_map$treatment)
                    ),
                    dplyr::across(
                        dplyr::all_of(matching_feats_pt),
                        ~ dplyr::first(.x)
                    ),
                    .groups = "drop"
                )
            pt_adherence <- summarize_patient_adherence(
                dat,
                var_map,
                compliance_visits
            )
            adherent_ids <- pt_adherence[[var_map$id]][which(
                pt_adherence$AvgAdherence >= compliance_threshold
            )]
            train_dat[[compliant_col]] <- factor(
                as.integer(train_dat[[var_map$id]] %in% adherent_ids),
                levels = c(0, 1)
            )
            dat[[compliant_col]] <- factor(
                as.integer(dat[[var_map$id]] %in% adherent_ids),
                levels = c(0, 1)
            )
        } else {
            if (!(var_map$visit %in% names(dat))) {
                stop(sprintf(
                    "Column '%s' (var_map$visit) not found in data. Required for obs-level weighting.",
                    var_map$visit
                ))
            }
            train_dat <- dat
        }

        if (ps_target == "treatment") {
            trt_levels_all <- levels(dat[[var_map$treatment]])
            if (length(trt_levels_all) != 2) {
                stop(sprintf(
                    "ps_target='treatment' requires exactly 2 treatment levels; found %d (%s). Use ps_target='compliance' for multi-arm trials.",
                    length(trt_levels_all),
                    paste(trt_levels_all, collapse = ", ")
                ))
            }
            ps_outcome_col <- "..mlpscore_trt_binary"
            train_dat[[ps_outcome_col]] <- factor(
                treatment_indicator(train_dat[[var_map$treatment]]),
                levels = c(0, 1)
            )
        } else {
            ps_outcome_col <- compliant_col
        }

        if (ps_target == "treatment" && level == "obs") {
            fit_dat <- train_dat %>%
                dplyr::arrange(!!rlang::sym(var_map$id)) %>%
                dplyr::group_by(!!rlang::sym(var_map$id)) %>%
                dplyr::slice(1L) %>%
                dplyr::ungroup()
        } else {
            fit_dat <- train_dat
        }

        ps_outcome_levels <- unique(as.numeric(as.character(fit_dat[[
            ps_outcome_col
        ]])))
        ps_outcome_levels <- ps_outcome_levels[!is.na(ps_outcome_levels)]
        if (length(ps_outcome_levels) < 2) {
            p_const <- if (length(ps_outcome_levels) == 1) {
                ps_outcome_levels[1]
            } else {
                1
            }
            dat_aug <- dat %>%
                dplyr::mutate(
                    ps_glm = p_const,
                    ps_baseline = p_const,
                    ps_gbm = p_const,
                    ps_xgb = p_const,
                    ps_rf = p_const,
                    ps_twang = p_const,
                    w_glm = 1,
                    w_baseline = 1,
                    w_gbm = 1,
                    w_xgb = 1,
                    w_rf = 1,
                    w_twang = 1,
                    p_marg = p_const
                )
            dat_aug <- dat_aug %>%
                dplyr::select(-dplyr::starts_with("..mlpscore_"))
            return(new_mlpscore_result(
                dat_aug,
                outcome_type = outcome_type_label,
                weighting_level = level,
                ps_target = ps_target,
                estimand_label = describe_estimand(level, ps_target),
                var_map = var_map,
                control = control,
                degenerate_compliance = (ps_target == "compliance"),
                true_effects = attr(dat, "true_effects"),
                compliance_threshold = compliance_threshold,
                compliance_visits = compliance_visits,
                source_call = match.call()
            ))
        }

        matching_feats <- intersect(var_map$matching_features, names(train_dat))
        repeated_feats <- intersect(var_map$repeated_features, names(train_dat))
        visit_feat <- intersect(var_map$visit, names(train_dat))
        if (ps_target == "compliance") {
            ps_vars <- c(var_map$treatment, matching_feats)
            baseline_vars <- c(var_map$treatment, matching_feats)
        } else {
            if (length(matching_feats) == 0) {
                stop(
                    "ps_target='treatment' requires at least one matching feature in var_map$matching_features."
                )
            }
            ps_vars <- matching_feats
            baseline_vars <- matching_feats
        }
        if (level == "obs" && ps_target == "compliance") {
            ps_vars <- c(ps_vars, visit_feat, repeated_feats)
        }

        ps_formula <- as.formula(paste(
            ps_outcome_col,
            "~",
            paste(ps_vars, collapse = " + ")
        ))
        ps_recipe <- recipes::recipe(ps_formula, data = fit_dat) %>%
            recipes::step_unknown(
                recipes::all_nominal_predictors(),
                -recipes::all_outcomes()
            ) %>%
            recipes::step_novel(
                recipes::all_nominal_predictors(),
                -recipes::all_outcomes()
            ) %>%
            recipes::step_dummy(
                recipes::all_nominal_predictors(),
                -recipes::all_outcomes()
            ) %>%
            recipes::step_zv(recipes::all_predictors())
        if (ps_target != "treatment") {
            baseline_formula <- as.formula(paste(
                ps_outcome_col,
                "~",
                paste(baseline_vars, collapse = " + ")
            ))
            baseline_recipe <- recipes::recipe(
                baseline_formula,
                data = fit_dat
            ) %>%
                recipes::step_unknown(
                    recipes::all_nominal_predictors(),
                    -recipes::all_outcomes()
                ) %>%
                recipes::step_novel(
                    recipes::all_nominal_predictors(),
                    -recipes::all_outcomes()
                ) %>%
                recipes::step_dummy(
                    recipes::all_nominal_predictors(),
                    -recipes::all_outcomes()
                ) %>%
                recipes::step_zv(recipes::all_predictors())
        }

        preds_df <- fit_ps_models_crossfit(
            fit_dat = fit_dat,
            ps_outcome_col = ps_outcome_col,
            ps_vars = ps_vars,
            ps_recipe = ps_recipe,
            baseline_recipe = if (ps_target != "treatment") {
                baseline_recipe
            } else {
                NULL
            },
            control = control,
            var_map = var_map,
            ps_target = ps_target
        )
        rf_min_n <- attr(preds_df, "rf_min_n") %||%
            (if (isTRUE(control$test_mode)) 2L else 10L)

        existing_ps_w_cols <- intersect(
            c(get_ps_cols(train_dat), get_weight_cols(train_dat), "p_marg"),
            names(train_dat)
        )
        if (length(existing_ps_w_cols) > 0) {
            train_dat <- train_dat %>%
                dplyr::select(-dplyr::all_of(existing_ps_w_cols))
        }

        if (ps_target == "treatment" && level == "obs") {
            pt_preds <- fit_dat %>%
                dplyr::select(!!rlang::sym(var_map$id)) %>%
                dplyr::bind_cols(preds_df)
            train_dat_aug <- train_dat %>%
                dplyr::left_join(pt_preds, by = var_map$id)
        } else {
            train_dat_aug <- train_dat %>% dplyr::bind_cols(preds_df)
        }

        ps_weight_num_col <- if (ps_target == "treatment") {
            "..mlpscore_trt_num"
        } else {
            "..mlpscore_comp_num"
        }
        if (ps_target == "treatment") {
            train_dat_aug[[
                ps_weight_num_col
            ]] <- as.numeric(as.character(train_dat_aug[[ps_outcome_col]]))
        } else {
            train_dat_aug[[
                ps_weight_num_col
            ]] <- as.numeric(as.character(train_dat_aug[[compliant_col]]))
        }

        if ("p_marg" %in% names(train_dat_aug)) {
            train_dat_aug <- train_dat_aug %>%
                dplyr::select(-dplyr::all_of("p_marg"))
        }

        if (level == "obs" && ps_target == "compliance") {
            if (!(var_map$visit %in% names(train_dat_aug))) {
                stop(sprintf(
                    "Column '%s' (var_map$visit) not found in data. Required for obs-level weighting.",
                    var_map$visit
                ))
            }
            marg_prob <- train_dat_aug %>%
                dplyr::group_by(!!rlang::sym(var_map$visit)) %>%
                dplyr::summarize(
                    p_marg = mean(.data[[ps_weight_num_col]], na.rm = TRUE),
                    .groups = "drop"
                )
            train_dat_aug <- train_dat_aug %>%
                dplyr::left_join(
                    marg_prob,
                    by = setNames(var_map$visit, var_map$visit)
                )
        } else {
            if (
                ps_target == "treatment" && !is.null(control$known_allocation)
            ) {
                ka <- control$known_allocation
                if (length(ka) == 1) {
                    train_dat_aug$p_marg <- ka
                } else {
                    if (length(ka) != nrow(train_dat_aug)) {
                        stop(sprintf(
                            "Length of known_allocation (%d) does not match rows of data (%d).",
                            length(ka),
                            nrow(train_dat_aug)
                        ))
                    }
                    train_dat_aug$p_marg <- ka
                }
            } else {
                train_dat_aug$p_marg <- mean(
                    train_dat_aug[[ps_weight_num_col]],
                    na.rm = TRUE
                )
            }
        }

        if (!stabilize) {
            if (any(train_dat_aug$p_marg %in% c(0, 1))) {
                stop(
                    "Cannot compute unstabilized weights: marginal probability is 0 or 1."
                )
            }
        }

        train_dat_aug$p_marg <- pmax(1e-6, pmin(1 - 1e-6, train_dat_aug$p_marg))

        train_dat_aug <- train_dat_aug %>%
            dplyr::mutate(
                w_glm = compute_stabilized_weights(
                    ps_glm,
                    p_marg,
                    .data[[ps_weight_num_col]],
                    control$ps_clip_bounds,
                    stabilize
                ),
                w_baseline = compute_stabilized_weights(
                    ps_baseline,
                    p_marg,
                    .data[[ps_weight_num_col]],
                    control$ps_clip_bounds,
                    stabilize
                ),
                w_gbm = compute_stabilized_weights(
                    ps_gbm,
                    p_marg,
                    .data[[ps_weight_num_col]],
                    control$ps_clip_bounds,
                    stabilize
                ),
                w_xgb = compute_stabilized_weights(
                    ps_xgb,
                    p_marg,
                    .data[[ps_weight_num_col]],
                    control$ps_clip_bounds,
                    stabilize
                ),
                w_rf = compute_stabilized_weights(
                    ps_rf,
                    p_marg,
                    .data[[ps_weight_num_col]],
                    control$ps_clip_bounds,
                    stabilize
                ),
                w_twang = compute_stabilized_weights(
                    ps_twang,
                    p_marg,
                    .data[[ps_weight_num_col]],
                    control$ps_clip_bounds,
                    stabilize
                )
            )

        if ("ps_oracle" %in% names(train_dat_aug)) {
            train_dat_aug$w_oracle <- compute_stabilized_weights(
                train_dat_aug$ps_oracle,
                train_dat_aug$p_marg,
                train_dat_aug[[ps_weight_num_col]],
                control$ps_clip_bounds,
                stabilize
            )
        }

        if (ps_weight_num_col %in% names(train_dat_aug)) {
            train_dat_aug <- train_dat_aug %>%
                dplyr::select(-dplyr::all_of(ps_weight_num_col))
        }
        if (
            ps_target == "treatment" && ps_outcome_col %in% names(train_dat_aug)
        ) {
            train_dat_aug <- train_dat_aug %>%
                dplyr::select(-dplyr::all_of(ps_outcome_col))
        }

        if (level == "pt") {
            join_cols <- c(
                var_map$id,
                grep("^ps_|^w_|^p_marg", names(train_dat_aug), value = TRUE)
            )
            dat_aug <- dat %>%
                dplyr::left_join(
                    train_dat_aug %>% dplyr::select(dplyr::all_of(join_cols)),
                    by = setNames(var_map$id, var_map$id)
                )
        } else {
            dat_aug <- train_dat_aug
        }

        tuning_info <- list(
            glm = list(tuned = FALSE, engine = "glm"),
            baseline = list(tuned = FALSE, engine = "glm"),
            gbm = list(tuned = TRUE, method = "OOB", n_trees = "best_iter"),
            xgb = list(
                tuned = TRUE,
                method = "cv",
                nfold = 3,
                nrounds = "best_iteration"
            ),
            rf = list(
                tuned = isTRUE(control$tune_rf),
                engine = "ranger",
                trees = control$trees$rf,
                min_n = rf_min_n,
                tune_method = if (isTRUE(control$tune_rf)) {
                    "tune_grid/roc_auc"
                } else {
                    "fixed"
                }
            ),
            twang = list(
                tuned = TRUE,
                method = "es.mean.ATE",
                n_trees = control$trees$twang
            )
        )

        positivity_checks <- list()
        for (col in grep("^ps_", names(train_dat_aug), value = TRUE)) {
            positivity_checks[[col]] <- check_positivity(
                train_dat_aug,
                col,
                var_map = var_map,
                low_threshold = control$low_threshold,
                high_threshold = control$high_threshold
            )
        }

        clipping_info <- list()
        for (col in grep("^ps_", names(preds_df), value = TRUE)) {
            vals <- preds_df[[col]]
            clipped_low <- sum(vals <= control$ps_clip_bounds[1], na.rm = TRUE)
            clipped_high <- sum(vals >= control$ps_clip_bounds[2], na.rm = TRUE)
            clipping_info[[col]] <- list(
                clipped_low = clipped_low,
                clipped_high = clipped_high,
                total = length(vals),
                rate_low = clipped_low / length(vals),
                rate_high = clipped_high / length(vals)
            )
        }
        return(new_mlpscore_result(
            dat_aug,
            outcome_type = outcome_type_label,
            weighting_level = level,
            ps_target = ps_target,
            estimand_label = describe_estimand(level, ps_target),
            var_map = var_map,
            control = control,
            degenerate_compliance = FALSE,
            true_effects = attr(dat, "true_effects"),
            positivity_check = positivity_checks,
            clipping_info = clipping_info,
            tuning_info = tuning_info,
            compliance_threshold = compliance_threshold,
            compliance_visits = compliance_visits,
            source_call = match.call()
        ))
    }

    if (!is.null(seed)) {
        withr::with_seed(seed, run_estimate())
    } else {
        run_estimate()
    }
}

#' Apply Weight Trimming
#' @param weighted_data data frame with weights
#' @param quantiles numeric vector of two quantiles (default c(0.01, 0.99))
#' @param renormalize logical, whether to renormalize weights to mean 1 after trimming (default TRUE)
#' @export
trim_weights <- function(
    weighted_data,
    quantiles = c(0.01, 0.99),
    renormalize = TRUE
) {
    if (!is.data.frame(weighted_data)) {
        stop("weighted_data must be a data.frame.")
    }
    if (
        length(quantiles) != 2 ||
            quantiles[1] >= quantiles[2] ||
            any(quantiles < 0 | quantiles > 1)
    ) {
        stop(
            "quantiles must be a length-2 numeric vector with 0 <= q[1] < q[2] <= 1."
        )
    }

    current_trim <- attr(weighted_data, "trim_quantiles")
    if (!is.null(current_trim) && isTRUE(all.equal(current_trim, quantiles))) {
        return(weighted_data)
    }

    weight_cols <- grep("^w_", names(weighted_data), value = TRUE)

    if (length(weight_cols) == 0) {
        warning(
            "No weight columns (matching '^w_') found; data returned unchanged."
        )
        return(weighted_data)
    }

    trim_info <- list()
    for (w in weight_cols) {
        if (all(is.na(weighted_data[[w]]))) {
            warning(sprintf(
                "Weight column '%s' is entirely NA; skipping trimming for this column.",
                w
            ))
            next
        }
        bounds <- quantile(weighted_data[[w]], probs = quantiles, na.rm = TRUE)
        trimmed_low <- sum(weighted_data[[w]] < bounds[1], na.rm = TRUE)
        trimmed_high <- sum(weighted_data[[w]] > bounds[2], na.rm = TRUE)

        weighted_data[[w]] <- pmax(
            pmin(weighted_data[[w]], bounds[2]),
            bounds[1]
        )

        if (isTRUE(renormalize)) {
            m_w <- mean(weighted_data[[w]], na.rm = TRUE)
            if (m_w > 0) {
                weighted_data[[w]] <- weighted_data[[w]] / m_w
            }
        }

        trim_info[[w]] <- list(
            trimmed_low = trimmed_low,
            trimmed_high = trimmed_high,
            total = nrow(weighted_data),
            rate_low = trimmed_low / nrow(weighted_data),
            rate_high = trimmed_high / nrow(weighted_data)
        )
    }
    attr(weighted_data, "trim_quantiles") <- quantiles
    attr(weighted_data, "trim_info") <- trim_info
    return(weighted_data)
}

#' Compute stabilized or unstabilized weights from propensity scores
#'
#' @param ps numeric vector of propensity scores
#' @param p_marg numeric vector or scalar of marginal probabilities
#' @param y numeric vector of indicators (treatment or compliance)
#' @param clip_bounds numeric vector of length 2, bounds for clipping the propensity score
#' @param stabilize logical, whether to compute stabilized weights (default TRUE)
#'
#' @return A numeric vector of computed weights
#' @export
compute_stabilized_weights <- function(
    ps,
    p_marg,
    y,
    clip_bounds,
    stabilize = TRUE
) {
    validate_input(ps, "ps", "numeric")
    validate_input(p_marg, "p_marg", "numeric")
    validate_input(y, "y", "numeric")
    validate_input(clip_bounds, "clip_bounds", "numeric")
    validate_input(stabilize, "stabilize", "logical")
    ps_clipped <- pmax(clip_bounds[1], pmin(clip_bounds[2], ps))

    # Diagnose positivity violations: warn when clipping compresses a non-trivial
    # fraction of observations, which suggests a severe overlap problem.
    n_valid <- sum(!is.na(ps))
    if (n_valid > 0) {
        n_clipped_low <- sum(ps < clip_bounds[1], na.rm = TRUE)
        n_clipped_high <- sum(ps > clip_bounds[2], na.rm = TRUE)
        pct_clipped <- (n_clipped_low + n_clipped_high) / n_valid
        if (pct_clipped > 0.10) {
            rlang::warn(c(
                sprintf(
                    "clip_bounds [%.3g, %.3g] are compressing %.1f%% of propensity scores (%d of %d observations).",
                    clip_bounds[1],
                    clip_bounds[2],
                    pct_clipped * 100,
                    n_clipped_low + n_clipped_high,
                    n_valid
                ),
                i = paste0(
                    "This level of clipping suggests a severe positivity (overlap) violation. ",
                    "Run check_positivity() to diagnose the issue. Consider widening clip_bounds ",
                    "with caution, trimming non-overlapping units, or reconsidering covariate balance."
                )
            ))
        }
    }

    # Decouple p_marg clipping from PS clipping: marginal probabilities do not cause individual
    # weight spikes, so we only clip them strictly away from exactly 0/1 (using 1e-6).
    p_marg_clipped <- pmax(1e-6, pmin(1 - 1e-6, p_marg))

    num <- (p_marg_clipped^y) * ((1 - p_marg_clipped)^(1 - y))

    den <- (ps_clipped^y) * ((1 - ps_clipped)^(1 - y))

    if (any(den < .Machine$double.eps, na.rm = TRUE)) {
        warning(
            "Denominator in weight calculation is below machine precision; flooring to prevent infinite weights."
        )
    }
    den <- pmax(den, .Machine$double.eps)

    if (stabilize) {
        num / den
    } else {
        1 / den
    }
}
