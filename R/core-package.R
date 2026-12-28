# core-package.R
# Help pages for the package as a whole: overview and API stability.

#' clinss: sample size and power calculations for clinical trials
#'
#' Functions are named after what they calculate:
#' \describe{
#'   \item{\code{ss_*()}}{Sample size for a target power.}
#'   \item{\code{power_*()}}{Power for given sample sizes.}
#'   \item{\code{ss_ci_*()}}{Sample size for a target confidence interval
#'     width.}
#'   \item{\code{ci_*()}}{Expected confidence interval for given sample
#'     sizes.}
#' }
#'
#' @section Means:
#' \code{\link{ss_two_means}}, \code{\link{ss_one_mean}},
#' \code{\link{ss_paired_means}}, \code{\link{ss_mams_means}}
#'
#' @section Proportions:
#' \code{\link{ss_two_proportions}}, \code{\link{ss_one_proportion}}
#'
#' @section Time-to-event outcomes:
#' \code{\link{ss_one_hazard}}, \code{\link{ss_logrank}},
#' \code{\link{ss_logrank_lachin}}, \code{\link{ss_logrank_lakatos}},
#' \code{\link{ss_logrank_ni}}, \code{\link{ss_cox}},
#' \code{\link{ss_paired_survival}}, \code{\link{ss_win_ratio}},
#' \code{\link{ss_mams_survival}}
#'
#' @section Confidence intervals:
#' \code{\link{ss_ci_one_mean}}, \code{\link{ss_ci_paired_means}},
#' \code{\link{ss_ci_two_means}}, \code{\link{ss_ci_stratified_mean}},
#' \code{\link{ss_ci_one_proportion}},
#' \code{\link{ss_ci_stratified_proportion}},
#' \code{\link{ss_ci_two_proportions}},
#' \code{\link{ss_ci_ratio_proportions}},
#' \code{\link{ss_ci_paired_proportions}}, \code{\link{ss_ci_ve_cohort}},
#' \code{\link{ss_ci_ve_case_control}}, \code{\link{ss_ci_auc}},
#' \code{\link{ss_ci_hazard}}
#'
#' @section More information:
#' \code{vignette("clinss")} explains every module with examples.
#' \code{\link{clinss_result}} describes the returned object.
#' \code{\link{clinss_api}} lists what is guaranteed not to change.
#' The validation dossier is in
#' \code{system.file("validation", package = "clinss")}.
#'
#' @name clinss-package
#' @aliases clinss
#' @keywords package
NULL

#' API stability
#'
#' From version 0.6.0 the interface of \pkg{clinss} is stable: code written
#' for this version keeps working in later versions.
#'
#' @section What is stable:
#' \itemize{
#'   \item The names of the exported functions.
#'   \item The names, order, meaning and default values of their arguments.
#'   \item The names and meaning of the components of a
#'     \code{\link{clinss_result}} object, and the column names given by
#'     \code{as.data.frame()}.
#'   \item The conventions below.
#' }
#'
#' @section What can change:
#' \itemize{
#'   \item New functions, new arguments (always added at the end, with a
#'     default value that keeps earlier results) and new components.
#'   \item The text given by \code{print()}, \code{summary()} and
#'     \code{report()}.
#'   \item Functions that are not exported.
#'   \item Numerical results, only to correct an error. The correction is
#'     described in \code{NEWS.md} and in the validation log.
#' }
#'
#' @section How a stable element is removed:
#' It first gives a warning with \code{\link[base]{.Deprecated}} that names
#' the replacement, in at least one minor version. It is removed no earlier
#' than the next major version.
#'
#' @section Conventions:
#' \itemize{
#'   \item Group 1 is the treatment group, group 2 the control group.
#'     \code{ratio} is n2 / n1. Multi-arm designs are the exception: there
#'     \code{ratio} is the size of one treatment arm over the control arm.
#'   \item Hazard ratios are treatment over control.
#'   \item Probabilities, confidence levels and dropout are given between 0
#'     and 1, not in percent.
#'   \item Margins of means and proportions are positive numbers. Hazard
#'     ratio margins are ratios.
#'   \item \code{n} counts evaluable participants. \code{n_enrolled} adds
#'     dropout.
#'   \item \code{width} is the distance between the two limits, or between
#'     the estimate and the limit for a one-sided interval.
#' }
#'
#' @section How it is enforced:
#' \code{tests/api.R} compares the functions, arguments, default values and
#' result components with the list saved in \code{tests/api-reference.txt} at
#' every \code{R CMD check}.
#'
#' @name clinss_api
NULL
