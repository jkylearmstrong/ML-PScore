# data-raw/example_data.R
# ---------------------------------------------------------------------------
# Generates every dataset shipped in data/ with pslongSim.
#
# All records are simulated. No patient data is read or used, so the output can
# be distributed publicly.
#
#   remotes::install_github("jkylearmstrong/pslongSim@d7376c2")  # v0.3.9
#   Rscript data-raw/example_data.R                              # from the root
#
# pslongSim is needed only to rebuild the data. It is deliberately not listed
# in DESCRIPTION (see SEPARATION_NOTES.md).
# ---------------------------------------------------------------------------

library(pslongSim)

# Simulate one trial with continuous (beta) adherence and a continuous outcome.
# Arms differ in the outcome by `out_effect` and in adherence by `adh_shift`
# (logit scale).
simulate_trial <- function(
    num_patients,
    num_visits,
    out_effect,
    adh_shift,
    seed,
    adherence_intercept,
    adherence_on_outcome,
    outcome_intercept = 0,
    rho_uv = 0.4,
    age_range = c(18, 90),
    treatment_prefix = "Treatment_"
) {
    demo <- generate_patient_data_demographic(
        num_patients = num_patients,
        seed = seed,
        n_cohorts = length(out_effect),
        age_range = age_range,
        treatment_prefix = treatment_prefix
    )
    trt_map <- define_treatment_map(
        levels(demo$Treatment),
        adh_shift = adh_shift,
        out_effect = out_effect
    )
    dat <- generate_longitudinal_data(
        demo,
        num_visits = num_visits,
        seed = seed + 1L,
        trt_map = trt_map,
        adherence_type = "beta",
        compliance_threshold = 0.80,
        adherence_model = list(
            intercept = adherence_intercept,
            age = -0.005,
            male = -0.10,
            time_trend = 0.04,
            lag_comp = 0.80,
            se_effect = -0.7,
            biomarker_effect = 0.25
        ),
        outcome_model = list(
            intercept = outcome_intercept,
            adherence = adherence_on_outcome,
            se_effect = -0.5,
            biomarker_effect = 0.40,
            time_trend = 0.05,
            sd_subject = 0.7,
            sd_error = 1.0
        ),
        rho_uv = rho_uv
    )
    dat$Compliant <- factor(dat$Compliant, levels = c(0, 1))
    first <- dat$VisitNumber == 1L
    dat$BaselineBiomarker <- dat$Biomarker[first][
        match(dat$PatientID, dat$PatientID[first])
    ]
    dat
}

native_cols <- c(
    "PatientID",
    "VisitNumber",
    "Treatment",
    "Age",
    "GenderMale",
    "BaselineBiomarker",
    "Biomarker",
    "SideEffect",
    "Adherence",
    "Compliant",
    "Outcome"
)

# sim_data: three-arm trial, mean adherence ~80% ------------------------------
# Treatment does not shift adherence, so the true effects versus Treatment_1
# are exactly 1 (Treatment_2) and 2 (Treatment_3).
sim_data <- simulate_trial(
    num_patients = 300,
    num_visits = 3,
    out_effect = c(0, 1, 2),
    adh_shift = 0,
    seed = 2026L,
    adherence_intercept = 2.05,
    adherence_on_outcome = 0.9,
    outcome_intercept = 10
)[native_cols]

# corr_simulation: two arms at increasing unmeasured confounding --------------
# `r` is the correlation between the subject effects on adherence and outcome.
# Treatment lowers adherence and adherence has no effect on the outcome, so the
# true treatment effect is 0.5 at every r. Adherence-based analyses can drift from
# it through selection bias, on top of sampling noise (one trial per r).
corr_simulation <- do.call(
    rbind,
    lapply(c(0.1, 0.3, 0.5, 0.7, 0.9), function(r) {
        dat <- simulate_trial(
            num_patients = 200,
            num_visits = 5,
            out_effect = c(0, 0.5),
            adh_shift = c(0, -0.8),
            seed = 4100L,
            adherence_intercept = 1.8,
            adherence_on_outcome = 0,
            rho_uv = r
        )
        cbind(r = r, dat[native_cols])
    })
)
rownames(corr_simulation) <- NULL

# adherence_trial: two arms, two adherence measures, visits at months 0-12 ----
# The columns are rescaled pslongSim variables on arbitrary scales. They do not
# represent any disease, drug, or study.
trial <- simulate_trial(
    num_patients = 150,
    num_visits = 5,
    out_effect = c(0, 0.5),
    adh_shift = c(0, 0.5),
    seed = 7300L,
    adherence_intercept = 1.2,
    adherence_on_outcome = 0.9,
    age_range = c(18, 75),
    treatment_prefix = "Arm_"
)
set.seed(7302L)
n <- nrow(trial)
patient <- match(trial$PatientID, unique(trial$PatientID))
years_since_dx <- round(runif(max(patient), 0.5, 6), 2)
adherence_trial <- data.frame(
    id = 1000L + patient,
    visit_month = 3 * (trial$VisitNumber - 1),
    Treatment_Arm = ifelse(trial$Treatment == "Arm_1", "C", "I"),
    gender = ifelse(trial$GenderMale == 1, "Male", "Female"),
    age = trial$Age,
    YearsSinceDiagnosis = years_since_dx[patient],
    SeverityScore = round(5 - trial$Biomarker + rnorm(n, 0, 0.5), 2),
    FunctionScore = round(50 + 10 * trial$Biomarker, 1),
    Response = round(10 + trial$Outcome, 2),
    TakingAdherence = round(100 * trial$Adherence, 1),
    TimingAdherence = round(100 * trial$Adherence * rbeta(n, 18, 2), 1)
)

for (nm in c("sim_data", "corr_simulation", "adherence_trial")) {
    save(
        list = nm,
        file = file.path("data", paste0(nm, ".rda")),
        compress = "xz",
        version = 2
    )
}
