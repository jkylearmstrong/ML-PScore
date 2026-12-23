#' R function to generate patient data
#'
#' @param num_patients integer, number of patients to generate
#' @param seed integer, random seed
#' @param n_cohorts integer, number of treatment cohorts
#' @param age_dist function or list with mean/sd for age generation
#' @param gender_levels character vector of gender labels
#' @param treatment_prefix character, prefix for treatment cohort names
#' @param allocation_ratio numeric vector of allocation ratios for the cohorts
#'
#' @examples
#' demo <- generate_patient_data_demographic(num_patients = 10, n_cohorts = 2, seed = 1)
#' head(demo)
#'
#' @export
generate_patient_data_demographic <- function(
  num_patients = 1000,
  seed = 123,
  n_cohorts = 3,
  age_dist = NULL,
  gender_levels = c("Male", "Female"),
  treatment_prefix = "Treatment_",
  allocation_ratio = NULL
) {
  num_patients_num <- suppressWarnings(as.numeric(num_patients))
  if (length(num_patients_num) != 1 || is.na(num_patients_num) || !is.finite(num_patients_num) || num_patients_num <= 0 || num_patients_num != round(num_patients_num)) {
    stop("num_patients must be a single positive integer.")
  }
  num_patients <- as.integer(num_patients_num)
  if (n_cohorts != round(n_cohorts)) {
    warning("n_cohorts was truncated to integer")
  }
  n_cohorts <- as.integer(round(n_cohorts))
  if (is.na(n_cohorts) || length(n_cohorts) != 1 || n_cohorts < 2) {
    stop("n_cohorts must be a single positive integer of at least 2.")
  }
  if (num_patients < n_cohorts) {
    stop(sprintf(
      "num_patients (%d) must be >= n_cohorts (%d) to ensure at least one patient per arm.",
      num_patients, n_cohorts
    ))
  }
  if (is.null(gender_levels) || !is.character(gender_levels) || length(gender_levels) == 0 || any(is.na(gender_levels)) || any(gender_levels == "")) {
    stop("gender_levels must be a non-empty character vector with no missing or blank values.")
  }
  if (anyDuplicated(gender_levels)) {
    stop("gender_levels must not contain duplicate values.")
  }

  run_gen <- function() {
    width <- max(4, nchar(as.character(num_patients)))
    patient_ids <- paste0("P", sprintf(paste0("%0", width, "d"), seq_len(num_patients)))

    if (is.null(age_dist)) {
      ages <- sample(seq.int(18, 90), num_patients, replace = TRUE)
    } else if (is.function(age_dist)) {
      ages <- suppressWarnings(as.numeric(age_dist(num_patients)))
      if (length(ages) != num_patients || anyNA(ages) || any(!is.finite(ages))) {
        stop("age_dist function must return a finite numeric vector of length num_patients.")
      }
      ages <- round(ages)
    } else if (is.list(age_dist) && !is.null(age_dist$mean) && !is.null(age_dist$sd)) {
      mean_val <- suppressWarnings(as.numeric(age_dist$mean))
      sd_val <- suppressWarnings(as.numeric(age_dist$sd))
      if (is.na(mean_val) || is.na(sd_val) || sd_val < 0) {
        stop("age_dist$mean must be numeric and age_dist$sd must be non-negative numeric.")
      }
      ages <- round(rnorm(num_patients, mean = mean_val, sd = sd_val))
    } else {
      stop("age_dist must be a function, or a list with 'mean' and 'sd'.")
    }
    ages <- pmax(pmin(ages, 110), 0)

    genders <- sample(gender_levels, num_patients, replace = TRUE)

    if (is.null(allocation_ratio)) {
      allocation_ratio <- rep(1, n_cohorts)
    }
    if (any(!is.finite(allocation_ratio)) || any(allocation_ratio < 0)) {
      stop("allocation_ratio must be non-negative and finite.")
    }
    if (sum(allocation_ratio) == 0) {
      stop("allocation_ratio cannot be all zeros.")
    }
    if (length(allocation_ratio) != n_cohorts) {
      stop("allocation_ratio must have length equal to n_cohorts.")
    }
    cohorts <- paste0(treatment_prefix, seq_len(n_cohorts))
    probs <- allocation_ratio / sum(allocation_ratio)
    expected <- probs * num_patients
    counts <- floor(expected)
    remainder <- num_patients - sum(counts)
    if (remainder > 0) {
      order_idx <- order(expected - counts, decreasing = TRUE)
      counts[order_idx[seq_len(remainder)]] <- counts[order_idx[seq_len(remainder)]] + 1L
    }
    if (any(counts == 0)) {
      zero_idx <- which(counts == 0)
      for (idx in zero_idx) {
        donor <- which.max(counts)
        if (counts[donor] <= 1) {
          stop(sprintf(
            "num_patients (%d) must be >= n_cohorts (%d) to ensure at least one patient per arm.",
            num_patients, n_cohorts
          ))
        }
        counts[donor] <- counts[donor] - 1L
        counts[idx] <- counts[idx] + 1L
      }
    }
    treatments <- sample(rep(cohorts, times = counts))

    data.frame(
      PatientID = patient_ids,
      Age = as.numeric(ages),
      Gender = factor(genders, levels = gender_levels),
      DiseaseSeverity = runif(num_patients, 1, 10),
      ComorbidityIndex = sample(0:5, num_patients, replace = TRUE),
      Treatment = factor(treatments, levels = paste0(treatment_prefix, seq_len(n_cohorts))),
      stringsAsFactors = FALSE
    )
  }

  if (!is.null(seed)) {
    withr::with_seed(seed, run_gen())
  } else {
    run_gen()
  }
}

#' Generate longitudinal patient data with adherence and outcomes
#'
#' @param patient_data data.frame from generate_patient_data_demographic
#' @param num_visits integer, number of visits per patient
#' @param seed integer, random seed
#' @param adherence_model list or function defining adherence logic. If a list,
#'   supported keys are \code{intercept}, \code{trt_shift}, \code{age},
#'   \code{male}, \code{severity}, \code{comorbidity}, \code{time_trend},
#'   \code{lag_comp}, \code{concurrent_med}, \code{symptom_score}, and
#'   \code{sd_subject}. If a function, it is called as
#'   \code{f(row, prev_compliance)} and must return one finite probability.
#' @param adherence_type character, one of "binary", "beta", "binomial"
#' @param days_per_visit integer, days in a visit window
#' @param beta_concentration numeric, concentration parameter for beta distribution
#'   when \code{adherence_type = "beta"}. Must be positive.
#' @param compliance_threshold numeric, threshold for binary compliance
#' @param outcome_model list or function defining outcome logic. If a list,
#'   supported keys are \code{intercept}, \code{trt_effect},
#'   \code{adherence}, \code{severity}, \code{comorbidity},
#'   \code{time_trend}, \code{concurrent_med}, \code{symptom_score},
#'   \code{sd_subject}, and \code{sd_error}. If a function, it is called as
#'   \code{f(patient_visits)} and must return a numeric vector of length
#'   \code{num_visits}.
#' @param outcome_type character, "continuous" or "binary"
#' @param rho_uv numeric, correlation between adherence and outcome random effects
#' @param start_date Date, starting date of study
#' @param visit_spacing_days integer, nominal days between visits
#' @param visit_jitter_days integer, max days of jitter for visits
#' @param empirical logical, whether to use empirical = TRUE in MASS::mvrnorm
#'
#' @examples
#' demo <- generate_patient_data_demographic(num_patients = 10, n_cohorts = 2, seed = 1)
#' fup <- generate_patient_data_follow_up(demo, num_visits = 2, seed = 2)
#' head(fup)
#'
#' @export
generate_patient_data_follow_up <- function(
  patient_data,
  num_visits = 5,
  seed = 1234,
  adherence_model = list(),
  adherence_type = c("binary", "beta", "binomial"),
  days_per_visit = 30,
  beta_concentration = 30,
  compliance_threshold = 0.80,
  outcome_model = list(),
  outcome_type = c("continuous", "binary"),
  rho_uv = 0.4,
  start_date = as.Date("2024-01-01"),
  visit_spacing_days = 30,
  visit_jitter_days = 7,
  empirical = FALSE
) {
  if (is.null(patient_data) || nrow(patient_data) == 0) {
    return(data.frame())
  }

  required_cols <- c("PatientID", "Treatment", "Age", "Gender", "DiseaseSeverity", "ComorbidityIndex")
  missing_cols <- setdiff(required_cols, names(patient_data))
  if (length(missing_cols) > 0) {
    stop("patient_data is missing required columns: ", paste(missing_cols, collapse = ", "))
  }

  empirical_flag <- isTRUE(as.logical(empirical))
  if (empirical_flag && nrow(patient_data) < 3) {
    stop("empirical = TRUE requires at least 3 patients for a 2x2 covariance matrix.")
  }
  if (!inherits(start_date, "Date") || length(start_date) != 1 || is.na(start_date)) {
    stop("start_date must be a single valid Date.")
  }

  num_visits <- as.integer(num_visits)
  if (is.na(num_visits) || length(num_visits) != 1 || num_visits <= 0) {
    stop("num_visits must be a single positive integer.")
  }
  rho_uv <- as.numeric(rho_uv)
  if (is.na(rho_uv) || length(rho_uv) != 1 || rho_uv < -1 || rho_uv > 1) {
    stop("rho_uv must be a single numeric value between -1 and 1.")
  }
  compliance_threshold <- as.numeric(compliance_threshold)
  if (is.na(compliance_threshold) || length(compliance_threshold) != 1 || compliance_threshold <= 0 || compliance_threshold > 1) {
    stop("compliance_threshold must be in (0, 1]. Use 0 < t <= 1.")
  }
  visit_spacing_days <- as.numeric(visit_spacing_days)
  visit_jitter_days <- as.numeric(visit_jitter_days)
  if (is.na(visit_spacing_days) || length(visit_spacing_days) != 1 || visit_spacing_days <= 0) {
    stop("visit_spacing_days must be a single positive number.")
  }
  if (is.na(visit_jitter_days) || length(visit_jitter_days) != 1 || visit_jitter_days < 0) {
    stop("visit_jitter_days must be a single non-negative number.")
  }
  if (visit_spacing_days <= 2 * visit_jitter_days) {
    stop("visit_spacing_days must be greater than 2 * visit_jitter_days to prevent visits from occurring out of chronological order.")
  }

  is_test_mode <- getOption("MLPScore.test_mode", FALSE) || (Sys.getenv("MLPSCORE_TEST_MODE") == "true")
  if (!is_test_mode && !is.null(patient_data$Treatment)) {
    n_per_arm <- table(patient_data$Treatment)
    if (any(n_per_arm < 100)) {
      warning("Sample size is less than 100 per treatment arm. The realized covariance of random effects may deviate from the specified rho_uv.")
    }
  }

  adherence_type <- match.arg(adherence_type)
  outcome_type <- match.arg(outcome_type)

    run_follow_up <- function() {
    inv_logit <- function(z) 1 / (1 + exp(-z))

    gender_levels <- levels(patient_data$Gender)
    if (is.null(gender_levels)) {
      gender_levels <- unique(patient_data$Gender)
    }
    ref_gender <- if ("Male" %in% gender_levels) "Male" else if (length(gender_levels) > 0) gender_levels[1] else "Male"

    trt_levels <- levels(patient_data$Treatment)
    if (is.null(trt_levels)) {
      trt_levels <- unique(as.character(patient_data$Treatment))
    }
    n <- nrow(patient_data)
    T_vis <- num_visits

    if (adherence_type == "beta") {
      beta_concentration <- as.numeric(beta_concentration)
      if (is.na(beta_concentration) || beta_concentration <= 0) {
        stop("beta_concentration must be a positive number when adherence_type = 'beta'.")
      }
    }
    if (adherence_type == "binomial") {
      if (!is.numeric(days_per_visit) || length(days_per_visit) != 1 || days_per_visit < 1) {
        stop("days_per_visit must be a positive integer when adherence_type = 'binomial'.")
      }
      if (days_per_visit != round(days_per_visit)) {
        warning("days_per_visit was truncated to integer.")
      }
      days_per_visit <- as.integer(days_per_visit)
    }

    sd_u <- if (is.function(outcome_model)) 1.0 else as.numeric(outcome_model$sd_subject %||% .default_outcome_sd_subject)
    sd_v <- if (is.function(adherence_model)) 1.0 else as.numeric(adherence_model$sd_subject %||% .default_adherence_sd_subject)

    if (sd_u < 0 || sd_v < 0) {
      stop("sd_subject values must be non-negative.")
    }
    if (sd_u == 0 || sd_v == 0) {
      warning("sd_u or sd_v is 0; realized subject-level variation or correlation may be degenerate.")
    }
    if (abs(rho_uv) >= 1 && sd_u > 0 && sd_v > 0) {
      stop("rho_uv at +/-1 with non-zero SDs produces singular covariance.")
    }

    Sigma <- matrix(c(
      sd_v^2, rho_uv * sd_u * sd_v,
      rho_uv * sd_u * sd_v, sd_u^2
    ), nrow = 2)
    uv <- MASS::mvrnorm(n = n, mu = c(0, 0), Sigma = Sigma, empirical = empirical_flag)
    patient_v <- uv[, 1]
    patient_u <- uv[, 2]

    N_total <- n * T_vis

    # Pre-allocate columns using vectorized rep()
    PatientID_vec <- rep(patient_data$PatientID, each = T_vis)
    Treatment_vec <- rep(patient_data$Treatment, each = T_vis)
    Age_vec <- rep(patient_data$Age, each = T_vis)
    GenderRef_vec <- rep(as.integer(patient_data$Gender == ref_gender), each = T_vis)
    DiseaseSeverity_vec <- rep(patient_data$DiseaseSeverity, each = T_vis)
    ComorbidityIndex_vec <- rep(patient_data$ComorbidityIndex, each = T_vis)
    VisitNumber_vec <- rep(seq_len(T_vis), times = n)
    v_i_vec <- rep(patient_v, each = T_vis)
    u_i_vec <- rep(patient_u, each = T_vis)

    has_trt_shift <- !is.function(adherence_model)
    if (has_trt_shift) {
        shifts <- unlist(adherence_model$trt_shift) %||% setNames(rep(0, length(trt_levels)), trt_levels)
        aligned_shifts <- setNames(rep(0, length(trt_levels)), trt_levels)
        if (length(shifts) > 0 && !is.null(names(shifts))) {
          common_names <- intersect(names(shifts), trt_levels)
          aligned_shifts[common_names] <- shifts[common_names]
        }
        trt_shift_vec <- as.numeric(aligned_shifts[as.character(Treatment_vec)])
        trt_shift_vec[is.na(trt_shift_vec)] <- 0
    }

    has_trt_effect <- !is.function(outcome_model)
    if (has_trt_effect) {
        effects <- unlist(outcome_model$trt_effect) %||% setNames(rep(0, length(trt_levels)), trt_levels)
        aligned_effects <- setNames(rep(0, length(trt_levels)), trt_levels)
        if (length(effects) > 0 && !is.null(names(effects))) {
          common_names <- intersect(names(effects), trt_levels)
          aligned_effects[common_names] <- effects[common_names]
        }
        trt_effect_vec <- as.numeric(aligned_effects[as.character(Treatment_vec)])
        trt_effect_vec[is.na(trt_effect_vec)] <- 0
    }

    Adherence_vec <- numeric(N_total)
    Compliant_vec <- integer(N_total)
    ConcurrentMedication_vec <- integer(N_total)
    SymptomScore_vec <- numeric(N_total)
    Outcome_vec <- if (outcome_type == "continuous") numeric(N_total) else integer(N_total)
    VisitDate_vec <- start_date + rep(0L, N_total)

    for (j in seq_len(n)) {
      idx_range <- ((j - 1) * T_vis + 1):(j * T_vis)
      p_row <- patient_data[j, ]
      
      prev_comp <- 0
      prev_symptom <- 0
      
      for (t in seq_len(T_vis)) {
        idx_in_range <- idx_range[t]
        
        if (t == 1) {
          symptom_score <- 0.5 * p_row$DiseaseSeverity + rnorm(1L, 0, 1.0)
        } else {
          symptom_score <- 0.5 * prev_symptom + 0.3 * p_row$DiseaseSeverity + rnorm(1L, 0, 1.0)
        }
        symptom_score <- pmax(pmin(symptom_score, 20), 0)
        SymptomScore_vec[idx_in_range] <- symptom_score
        prev_symptom <- symptom_score
        
        trt_num <- match(as.character(p_row$Treatment), trt_levels)
        if (is.na(trt_num)) {
          warning(
            "Unmatched treatment level '", as.character(p_row$Treatment),
            "' for PatientID '", as.character(p_row$PatientID),
            "'; defaulting concurrent-medication effect to reference arm."
          )
        }
        trt_num <- ifelse(is.na(trt_num), 1, trt_num)
        lp_med <- -1 + 0.2 * p_row$DiseaseSeverity + 0.1 * (t - 1) + 0.1 * symptom_score + 0.2 * (trt_num - 1)
        concurrent_med <- rbinom(1L, 1L, inv_logit(lp_med))
        ConcurrentMedication_vec[idx_in_range] <- concurrent_med
        
        if (is.function(adherence_model)) {
          row_df <- data.frame(
              PatientID = p_row$PatientID,
              Treatment = p_row$Treatment,
              Age = p_row$Age,
              GenderRef = GenderRef_vec[idx_in_range],
              DiseaseSeverity = p_row$DiseaseSeverity,
              ComorbidityIndex = p_row$ComorbidityIndex,
              VisitNumber = t,
              v_i = patient_v[j],
              u_i = patient_u[j],
              stringsAsFactors = FALSE
          )
          if (has_trt_shift) row_df$trt_shift <- trt_shift_vec[idx_in_range]
          p_adhere <- suppressWarnings(as.numeric(adherence_model(row_df, prev_comp)))
          if (length(p_adhere) != 1 || is.na(p_adhere) || !is.finite(p_adhere)) {
            stop("adherence_model function must return a single finite numeric value.")
          }
          p_adhere <- pmax(pmin(p_adhere, 1), 0)
        } else {
          lp <- as.numeric(adherence_model$intercept %||% 0) +
            trt_shift_vec[idx_in_range] +
            as.numeric(adherence_model$age %||% 0) * p_row$Age +
            as.numeric(adherence_model$male %||% 0) * GenderRef_vec[idx_in_range] +
            as.numeric(adherence_model$severity %||% 0) * p_row$DiseaseSeverity +
            as.numeric(adherence_model$severity_sq %||% 0) * (p_row$DiseaseSeverity^2) +
            as.numeric(adherence_model$comorbidity %||% 0) * p_row$ComorbidityIndex +
            as.numeric(adherence_model$time_trend %||% 0) * (t - 1) +
            patient_v[j] +
            as.numeric(adherence_model$lag_comp %||% 0) * prev_comp +
            as.numeric(adherence_model$concurrent_med %||% -0.3) * concurrent_med +
            as.numeric(adherence_model$symptom_score %||% -0.2) * symptom_score
          p_adhere <- inv_logit(lp)
        }
        
        if (adherence_type == "binary") {
          comp <- rbinom(1L, 1L, p_adhere)
          adherence <- as.numeric(comp)
        } else if (adherence_type == "beta") {
          k <- as.numeric(beta_concentration)
          a <- max(p_adhere * k, 1e-6)
          b <- max((1 - p_adhere) * k, 1e-6)
          adherence <- stats::rbeta(1L, a, b)
          comp <- as.integer(adherence > as.numeric(compliance_threshold))
        } else {
          count <- rbinom(1L, days_per_visit, p_adhere)
          adherence <- count / days_per_visit
          comp <- as.integer(adherence > as.numeric(compliance_threshold))
        }
        Adherence_vec[idx_in_range] <- adherence
        Compliant_vec[idx_in_range] <- comp
        prev_comp <- comp
      }
      
      pat_df_tmp <- data.frame(
          PatientID = rep(p_row$PatientID, T_vis),
          Treatment = rep(p_row$Treatment, T_vis),
          Age = rep(p_row$Age, T_vis),
          GenderRef = GenderRef_vec[idx_range],
          DiseaseSeverity = rep(p_row$DiseaseSeverity, T_vis),
          ComorbidityIndex = rep(p_row$ComorbidityIndex, T_vis),
          VisitNumber = seq_len(T_vis),
          v_i = rep(patient_v[j], T_vis),
          u_i = rep(patient_u[j], T_vis),
          Adherence = Adherence_vec[idx_range],
          Compliant = Compliant_vec[idx_range],
          ConcurrentMedication = ConcurrentMedication_vec[idx_range],
          SymptomScore = SymptomScore_vec[idx_range],
          stringsAsFactors = FALSE
      )
      if (has_trt_shift) pat_df_tmp$trt_shift <- trt_shift_vec[idx_range]
      if (has_trt_effect) pat_df_tmp$trt_effect <- trt_effect_vec[idx_range]
      
      if (is.function(outcome_model)) {
        y_val <- suppressWarnings(as.numeric(outcome_model(pat_df_tmp)))
        if (length(y_val) != T_vis) {
          stop(sprintf("outcome_model function must return a vector of length %d (num_visits); got %d.",
                       T_vis, length(y_val)))
        }
        if (anyNA(y_val) || any(!is.finite(y_val))) {
          stop("outcome_model function must return a finite numeric vector.")
        }
      } else {
        eff_input <- if (adherence_type == "binary") pat_df_tmp$Compliant else pat_df_tmp$Adherence
        y_lp <- as.numeric(outcome_model$intercept %||% 0) +
          pat_df_tmp$trt_effect +
          as.numeric(outcome_model$adherence %||% 0) * eff_input +
          as.numeric(outcome_model$severity %||% 0) * pat_df_tmp$DiseaseSeverity +
          as.numeric(outcome_model$severity_sq %||% 0) * (pat_df_tmp$DiseaseSeverity^2) +
          as.numeric(outcome_model$comorbidity %||% 0) * pat_df_tmp$ComorbidityIndex +
          as.numeric(outcome_model$time_trend %||% 0) * (pat_df_tmp$VisitNumber - 1) +
          as.numeric(outcome_model$concurrent_med %||% -0.5) * pat_df_tmp$ConcurrentMedication +
          as.numeric(outcome_model$symptom_score %||% 0.4) * pat_df_tmp$SymptomScore +
          pat_df_tmp$u_i

        if (outcome_type == "continuous") {
          y_val <- y_lp + rnorm(T_vis, 0, as.numeric(outcome_model$sd_error %||% 1.0))
        } else {
          y_val <- rbinom(T_vis, 1, inv_logit(y_lp))
        }
      }
      Outcome_vec[idx_range] <- y_val
      
      nom_days <- (seq_len(T_vis) - 1) * visit_spacing_days
      jitter_int <- floor(visit_jitter_days)
      jit <- sample.int(2L * jitter_int + 1L, T_vis, replace = TRUE) - (jitter_int + 1L)
      VisitDate_vec[idx_range] <- start_date + nom_days + jit
    }

    res <- data.frame(
      PatientID = PatientID_vec,
      Treatment = Treatment_vec,
      Age = Age_vec,
      GenderRef = GenderRef_vec,
      DiseaseSeverity = DiseaseSeverity_vec,
      ComorbidityIndex = ComorbidityIndex_vec,
      VisitNumber = VisitNumber_vec,
      VisitDate = VisitDate_vec,
      Adherence = Adherence_vec,
      Compliant = Compliant_vec,
      ConcurrentMedication = ConcurrentMedication_vec,
      SymptomScore = SymptomScore_vec,
      Outcome = Outcome_vec
    )

    if (length(unique(res$Compliant)) < 2) {
      warning(sprintf(
        "Only %d compliance level(s) observed (threshold=%.2f). Downstream PS models will fail. Adjust adherence_intercept or threshold.",
        length(unique(res$Compliant)),
        compliance_threshold
      ))
    }
    res$Compliant <- factor(res$Compliant, levels = c(0, 1))
    res$Treatment <- factor(res$Treatment, levels = trt_levels)
    res$GenderRef <- factor(res$GenderRef, levels = c(0, 1))
    res <- res[, c("PatientID", "Treatment", "Age", "GenderRef", "DiseaseSeverity", "ComorbidityIndex", "VisitNumber", "VisitDate", "Adherence", "Compliant", "ConcurrentMedication", "SymptomScore", "Outcome")]
    attr(res, "outcome_type") <- outcome_type
    res
  }

  if (!is.null(seed)) {
    withr::with_seed(seed, run_follow_up())
  } else {
    run_follow_up()
  }
}

#' Run simulation based on parameters
#' @param p list of parameters
#' @param seed optional seed for reproducibility
#' @return A data frame containing simulated longitudinal data
#' @examples
#' p <- list(num_patients = 10, num_visits = 2, n_cohorts = 2,
#'   rho_uv = 0.2, adherence_intercept = 0)
#' sim_dat <- run_simulation(p, seed = 1)
#' head(sim_dat)
#' @export
run_simulation <- function(p, seed = NULL) {
    p$num_patients <- p$num_patients %||% 1000
    p$num_visits <- p$num_visits %||% 5
    p$n_cohorts <- p$n_cohorts %||% 3
    p$rho_uv <- if (!is.null(p$rho_uv)) as.numeric(p$rho_uv) else 0
    p$adherence_intercept <- p$adherence_intercept %||% 0
    p$outcome_type <- p$outcome_type %||% "continuous"
    p$adherence_type <- p$adherence_type %||% "binomial"

    validate_params(p)

    n_coh <- as.numeric(p$n_cohorts %||% 3)
    trt_pref <- p$treatment_prefix %||% "Treatment_"

    demo <- generate_patient_data_demographic(
        num_patients = as.numeric(p$num_patients),
        n_cohorts = n_coh,
        treatment_prefix = trt_pref,
        seed = if (!is.null(seed)) seed else 123,
        allocation_ratio = p$allocation_ratio,
        age_dist = p$age_dist %||% NULL,
        gender_levels = p$gender_levels %||% c("Male", "Female")
    )

    out_type <- if (!is.null(p$outcome_type)) tolower(trimws(p$outcome_type)) else "continuous"
    ad_type <- if (!is.null(p$adherence_type)) tolower(trimws(p$adherence_type)) else "binomial"

    adherence_shifts <- setNames(
        sapply(seq_len(n_coh), function(i) {
            as.numeric(p[[paste0("trt", i, "_adherence_shift")]] %||% 0)
        }),
        paste0(trt_pref, seq_len(n_coh))
    )
    outcome_effects <- setNames(
        sapply(seq_len(n_coh), function(i) {
            as.numeric(p[[paste0("trt", i, "_outcome_effect")]] %||% 0)
        }),
        paste0(trt_pref, seq_len(n_coh))
    )

    start_date <- p$start_date %||% as.Date("2024-01-01")
    if (!inherits(start_date, "Date")) {
        start_date <- as.Date(start_date)
    }

    dat <- generate_patient_data_follow_up(
        patient_data = demo,
        num_visits = as.numeric(p$num_visits),
        seed = if (!is.null(seed)) seed + 1 else 456,
        adherence_type = ad_type,
        days_per_visit = as.numeric(p$days_per_visit %||% 30),
        beta_concentration = as.numeric(p$beta_concentration %||% 30),
        compliance_threshold = as.numeric(p$compliance_threshold %||% 0.80),
        adherence_model = list(
            intercept = as.numeric(p$adherence_intercept %||% 0),
            trt_shift = adherence_shifts,
            age = as.numeric(p$adherence_age %||% 0),
            male = as.numeric(p$adherence_male %||% 0),
            severity = as.numeric(p$adherence_severity %||% 0.5),
            severity_sq = as.numeric(p$adherence_severity_sq %||% 0),
            comorbidity = as.numeric(p$adherence_comorbidity %||% 0.2),
            time_trend = as.numeric(p$adherence_time_trend %||% 0),
            lag_comp = as.numeric(p$adherence_lag_comp %||% 0),
            sd_subject = as.numeric(p$adherence_sd_subject %||% .default_adherence_sd_subject),
            concurrent_med = as.numeric(p$adherence_concurrent_med %||% -0.3),
            symptom_score = as.numeric(p$adherence_symptom_score %||% -0.2)
        ),
        outcome_model = list(
            intercept = as.numeric(p$outcome_intercept %||% 0),
            trt_effect = outcome_effects,
            adherence = as.numeric(p$outcome_adherence %||% 0),
            severity = as.numeric(p$outcome_severity %||% 1.0),
            severity_sq = as.numeric(p$outcome_severity_sq %||% 0),
            comorbidity = as.numeric(p$outcome_comorbidity %||% 0.5),
            time_trend = as.numeric(p$outcome_time_trend %||% 0),
            sd_subject = as.numeric(p$outcome_sd_subject %||% .default_outcome_sd_subject),
            sd_error = if (out_type == "continuous") as.numeric(p$outcome_sd_error %||% 1.0) else NULL,
            concurrent_med = as.numeric(p$outcome_concurrent_med %||% -0.5),
            symptom_score = as.numeric(p$outcome_symptom_score %||% 0.4)
        ),
        outcome_type = out_type,
        rho_uv = as.numeric(p$rho_uv),
        start_date = start_date,
        visit_spacing_days = as.numeric(p$visit_spacing_days %||% 30),
        visit_jitter_days = as.numeric(p$visit_jitter_days %||% 7),
        empirical = isTRUE(as.logical(p$empirical))
    )

    dat <- dat %>%
        dplyr::mutate(
            Compliant = as.factor(.data$Compliant),
            Treatment = as.factor(.data$Treatment)
        )
    if ("GenderRef" %in% names(dat)) {
        dat$GenderRef <- as.factor(dat$GenderRef)
    }
    if ("GenderMale" %in% names(dat)) {
        dat$GenderMale <- as.factor(dat$GenderMale)
    }

    has_explicit_adh <- !is.null(p$expected_adherence_min) || !is.null(p$expected_adherence_max)
    has_explicit_comp <- !is.null(p$expected_compliance_min) || !is.null(p$expected_compliance_max)
    
    check_adherence_rate <- FALSE
    if (has_explicit_adh) {
        check_adherence_rate <- TRUE
    } else if (has_explicit_comp) {
        check_adherence_rate <- FALSE
    } else {
        check_adherence_rate <- ad_type %in% c("beta", "binomial")
    }

    if (check_adherence_rate) {
        obs_rate <- mean(dat$Adherence, na.rm = TRUE)
        expected_min <- p$expected_adherence_min %||% 0.70
        expected_max <- p$expected_adherence_max %||% 0.80
        rate_label <- "adherence"
    } else {
        obs_rate <- mean(as.numeric(as.character(dat$Compliant)), na.rm = TRUE)
        expected_min <- p$expected_compliance_min %||% 0.70
        expected_max <- p$expected_compliance_max %||% 0.80
        rate_label <- "compliance"
    }
    if (is.null(p$adherence_override) || !isTRUE(as.logical(p$adherence_override))) {
        if (obs_rate < expected_min || obs_rate > expected_max) {
            warning(sprintf("Observed %s rate (%.3f) is outside the expected [%.2f, %.2f] range. ",
                            rate_label, obs_rate, expected_min, expected_max))
        }
    }

    if (!isTRUE(p$.skip_true_effects)) {
        attr(dat, "true_effects") <- get_true_effects(p)
    }

    return(dat)
}
