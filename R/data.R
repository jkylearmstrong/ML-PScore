#' Synthetic Two-Arm Adherence Trial (adherence_trial)
#'
#' A simulated two-arm trial with two adherence measures, used as the default
#' input to \code{\link{run_real_data_analysis}}. The columns are rescaled
#' \pkg{pslongSim} variables. The scales are arbitrary and do not represent any
#' disease, drug, or study.
#'
#' @format A data frame with 750 rows (150 patients, 5 visits) and 11 variables:
#' \describe{
#'   \item{id}{Integer, unique patient identifier.}
#'   \item{visit_month}{Numeric, month of the visit (0, 3, 6, 9, or 12).}
#'   \item{Treatment_Arm}{Character, C (Control) or I (Intervention).}
#'   \item{gender}{Character, Male or Female.}
#'   \item{age}{Integer, age in years at baseline.}
#'   \item{YearsSinceDiagnosis}{Numeric, years since diagnosis at baseline.}
#'   \item{SeverityScore}{Numeric, severity score; higher is worse.}
#'   \item{FunctionScore}{Numeric, function score; higher is better.}
#'   \item{Response}{Numeric, continuous outcome.}
#'   \item{TakingAdherence}{Numeric, percentage of prescribed doses taken (0--100).}
#'   \item{TimingAdherence}{Numeric, percentage of doses taken on time (0--100).}
#' }
#' @source Simulated with \pkg{pslongSim}
#'   (\url{https://github.com/jkylearmstrong/pslongSim}) by
#'   \code{data-raw/example_data.R}. Contains no patient data.
"adherence_trial"

#' Simulated Trials at Increasing Confounding (corr_simulation)
#'
#' Five simulated two-arm trials that differ only in \code{r}, the correlation
#' between the unobserved subject effects on adherence and on the outcome.
#' Treatment lowers adherence, and adherence itself has no effect on the outcome,
#' so the true treatment effect is 0.5 at every \code{r}.
#'
#' @format A data frame with 5,000 rows (200 patients, 5 visits, 5 values of
#'   \code{r}) and 12 variables:
#' \describe{
#'   \item{r}{Numeric, subject-effect correlation (0.1, 0.3, 0.5, 0.7, or 0.9).}
#'   \item{PatientID}{Character, unique patient identifier (e.g., P0001).}
#'   \item{VisitNumber}{Integer, visit number within the patient's trajectory.}
#'   \item{Treatment}{Factor, randomized arm (\code{Treatment_1} is the reference).}
#'   \item{Age}{Integer, age in years at baseline.}
#'   \item{GenderMale}{Integer, 1 = male, 0 = female.}
#'   \item{BaselineBiomarker}{Numeric, \code{Biomarker} at the first visit.}
#'   \item{Biomarker}{Numeric, time-varying AR(1) biomarker.}
#'   \item{SideEffect}{Integer, 1 if a side effect occurred at the visit.}
#'   \item{Adherence}{Numeric, adherence at the visit (0--1).}
#'   \item{Compliant}{Factor, 1 if \code{Adherence} is at least 0.80, otherwise 0.}
#'   \item{Outcome}{Numeric, continuous outcome.}
#' }
#' @source Simulated with \pkg{pslongSim}
#'   (\url{https://github.com/jkylearmstrong/pslongSim}) by
#'   \code{data-raw/example_data.R}. Contains no patient data.
"corr_simulation"

#' Simulated Three-Arm Longitudinal Trial (sim_data)
#'
#' A simulated trial with mean adherence of about 80\%, used in the package
#' tutorial. Treatment does not affect adherence, so the true effects relative to
#' \code{Treatment_1} are 1 for \code{Treatment_2} and 2 for \code{Treatment_3}.
#'
#' @format A data frame with 900 rows (300 patients, 3 visits) and 11 variables:
#' \describe{
#'   \item{PatientID}{Character, unique patient identifier (e.g., P0001).}
#'   \item{VisitNumber}{Integer, visit number within the patient's trajectory.}
#'   \item{Treatment}{Factor, randomized arm (\code{Treatment_1}, \code{Treatment_2}, or \code{Treatment_3}).}
#'   \item{Age}{Integer, age in years at baseline.}
#'   \item{GenderMale}{Integer, 1 = male, 0 = female.}
#'   \item{BaselineBiomarker}{Numeric, \code{Biomarker} at the first visit.}
#'   \item{Biomarker}{Numeric, time-varying AR(1) biomarker.}
#'   \item{SideEffect}{Integer, 1 if a side effect occurred at the visit.}
#'   \item{Adherence}{Numeric, adherence at the visit (0--1).}
#'   \item{Compliant}{Factor, 1 if \code{Adherence} is at least 0.80, otherwise 0.}
#'   \item{Outcome}{Numeric, continuous outcome.}
#' }
#' @source Simulated with \pkg{pslongSim}
#'   (\url{https://github.com/jkylearmstrong/pslongSim}) by
#'   \code{data-raw/example_data.R}. Contains no patient data.
"sim_data"
