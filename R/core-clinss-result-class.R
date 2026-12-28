#' The clinss_result class
#'
#' Every \code{ss_*()} function in \pkg{clinss} returns an object of class
#' \code{clinss_result}.  It is a named list that carries the sample sizes,
#' achieved power, all design assumptions, the method label, and the
#' primary literature reference, making results self-documenting and
#' reproducible.
#'
#' @section Components:
#' \describe{
#'   \item{n}{Named integer vector of per-group evaluable sample sizes.}
#'   \item{n_total}{Total evaluable sample size.}
#'   \item{n_enrolled}{Total enrolled size after dropout inflation, or
#'     \code{NULL} when \code{dropout = 0}.}
#'   \item{power_target}{The \code{power} argument supplied by the user (the
#'     final-stage power for multi-stage time-to-event designs).}
#'   \item{power_achieved}{Power at the returned sample sizes (the overall
#'     pairwise power for multi-stage time-to-event designs).}
#'   \item{alpha}{Significance level used.}
#'   \item{sides}{1 (one-sided) or 2 (two-sided).}
#'   \item{hypothesis}{Character string: \code{"superiority"},
#'     \code{"noninferiority"}, \code{"superiority_margin"},
#'     \code{"equivalence"}, or \code{"estimation"} for confidence
#'     intervals.}
#'   \item{method}{Human-readable method label.}
#'   \item{reference}{Primary literature citation for the formula used.}
#'   \item{parameters}{Named list of design assumptions (effect, SD, margin,
#'     allocation ratio, etc.).}
#'   \item{dropout}{Dropout proportion used for \code{n_enrolled}.}
#'   \item{endpoint}{Endpoint type, which selects the wording of
#'     \code{report()}: \code{"continuous"}, \code{"two_proportions"},
#'     \code{"one_proportion"}, \code{"mams_means"},
#'     \code{"mams_survival"}, \code{"survival"} or
#'     \code{"confidence_interval"}.}
#'   \item{events}{Time-to-event procedures and some confidence intervals:
#'     number of events expected or required,
#'     per group when there are two groups.}
#'   \item{aim}{Time-to-event procedures only: the objective, as worded by
#'     \code{report()}.}
#'   \item{conf_level, interval}{Confidence interval procedures only:
#'     confidence level and type of interval.}
#'   \item{width_target, width_achieved}{Confidence interval procedures only:
#'     requested width and width expected at the returned sample size. For a
#'     one-sided limit, the distance from the estimate to the limit.}
#'   \item{ci}{Confidence interval procedures only: estimate and expected
#'     limits. \code{power_target} and \code{power_achieved} are \code{NULL}.}
#'   \item{target}{Confidence interval procedures only: the quantity
#'     estimated, as worded by \code{report()}.}
#'   \item{tables}{Multi-arm and stratified designs only: a named list of data
#'     frames (stopping boundaries, stage-wise design, probabilities of arms
#'     passing each stage, sample size per stratum).}
#'   \item{operating}{Multi-arm multi-stage time-to-event designs only:
#'     pairwise error rate and power, familywise error rate and its
#'     simulation standard error, power for any and for all effective arms.}
#'   \item{notes}{Multi-arm multi-stage time-to-event designs only: messages
#'     about the design (zero-length stages, FWER control, accrual stop).}
#'   \item{outcomes, correlation}{Multi-arm multi-stage time-to-event designs
#'     only: assumptions about the intermediate and definitive outcomes, and
#'     correlation matrix of the test statistics.}
#'   \item{call}{The call that created the object.}
#' }
#'
#' @section Methods:
#' \describe{
#'   \item{\code{\link{print.clinss_result}}}{Compact one-screen summary.}
#'   \item{\code{\link{summary.clinss_result}}}{Full output including
#'     assumptions and reference.}
#'   \item{\code{\link{as.data.frame.clinss_result}}}{One-row data frame,
#'     useful for sensitivity tables.}
#'   \item{\code{\link{report}}}{Protocol-ready sentence for use in
#'     statistical analysis plans and study protocols.}
#' }
#'
#' @name clinss_result
#' @aliases clinss_result-class
NULL
