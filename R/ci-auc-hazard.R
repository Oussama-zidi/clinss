# ci-auc-hazard.R
# Confidence intervals for the area under a ROC curve and for an exponential
# hazard rate.

#' @keywords internal
REF_CI_AUC <- paste(
  "Hanley, J.A., McNeil, B.J. (1982). The meaning and use of the area under",
  "a receiver operating characteristic (ROC) curve. Radiology, 143, 29-36.")

#' @keywords internal
REF_CI_HAZARD <- paste(
  "Lawless, J.F. (2003). Statistical Models and Methods for Lifetime Data,",
  "2nd ed. Wiley, Chapter 4.")

#' Expected confidence interval for the area under a ROC curve
#'
#' Normal interval with the standard error of Hanley and McNeil (1982):
#' \deqn{SE^2 = \frac{A(1-A) + (n_1-1)(Q_1-A^2) + (n_2-1)(Q_2-A^2)}{n_1 n_2},}
#' with \eqn{Q_1 = A/(2-A)} and \eqn{Q_2 = 2A^2/(1+A)}.
#'
#' @inheritParams ci_one_mean
#' @param n1 Number of participants with the condition.
#' @param n2 Number of participants without the condition.
#' @param auc Expected area under the curve.
#'
#' @inherit ci_one_mean return
#'
#' @references
#' Hanley, J.A., McNeil, B.J. (1982). The meaning and use of the area under a
#' receiver operating characteristic (ROC) curve. \emph{Radiology}, 143,
#' 29--36.
#'
#' @examples
#' ci_auc(n1 = 79, auc = 0.9)
#'
#' @export
ci_auc <- function(n1, n2 = n1, auc, conf_level = 0.95,
                   interval = c("two_sided", "lower", "upper")) {
  interval <- match.arg(interval)
  check_positive(n1, "n1")
  check_positive(n2, "n2")
  check_prob(auc, "auc")
  check_prob(conf_level, "conf_level")
  q1 <- auc / (2 - auc)
  q2 <- 2 * auc^2 / (1 + auc)
  se <- sqrt((auc * (1 - auc) + (n1 - 1) * (q1 - auc^2) +
                (n2 - 1) * (q2 - auc^2)) / (n1 * n2))
  half <- stats::qnorm(1 - ci_tail(conf_level, interval)) * se
  ci_limits(auc, auc - half, auc + half, interval, 0, 1)
}

#' Sample size for the confidence interval of the area under a ROC curve
#'
#' Smallest sample size whose expected confidence interval for the area under
#' the curve is no wider than \code{width}.
#'
#' @inheritParams ci_auc
#' @inheritParams ss_ci_one_mean
#' @param ratio Number of participants without the condition per participant
#'   with the condition.
#'
#' @return A \code{\link{clinss_result}} object.
#'
#' @inherit ci_auc references
#'
#' @examples
#' ss_ci_auc(width = 0.10, auc = 0.80)
#'
#' @export
ss_ci_auc <- function(width, auc, conf_level = 0.95,
                      interval = c("two_sided", "lower", "upper"), ratio = 1,
                      dropout = 0) {
  interval <- match.arg(interval)
  check_ci_inputs(width, conf_level, dropout)
  check_positive(ratio, "ratio")
  size2 <- function(n1) max(2, ceiling(ratio * n1))
  ci_at <- function(n1) ci_auc(n1, size2(n1), auc, conf_level, interval)
  n1 <- smallest_n_ci(ci_at, width, interval)
  new_ci_result(
    n = c(positive = n1, negative = as.integer(size2(n1))), ci = ci_at(n1),
    width = width, conf_level = conf_level, interval = interval,
    target = "the area under the ROC curve",
    method = "Confidence Interval for the Area Under a ROC Curve",
    reference = REF_CI_AUC, parameters = list(auc = auc, ratio = ratio),
    dropout = dropout)
}

#' Expected confidence interval for an exponential hazard rate
#'
#' Chi-square interval for the hazard rate, exact when follow-up stops at a
#' fixed number of events \eqn{E}:
#' \deqn{\hat\lambda\,\chi^2_{\alpha/2,\,2E}/(2E) \le \lambda \le
#'   \hat\lambda\,\chi^2_{1-\alpha/2,\,2E}/(2E).}
#'
#' @inheritParams ci_one_mean
#' @param events Number of events.
#' @param hazard Expected hazard rate.
#'
#' @inherit ci_one_mean return
#'
#' @references
#' Lawless, J.F. (2003). \emph{Statistical Models and Methods for Lifetime
#' Data}, 2nd ed. Wiley. Chapter 4.
#'
#' @examples
#' ci_hazard(events = 96, hazard = 1)
#'
#' @export
ci_hazard <- function(events, hazard, conf_level = 0.95,
                      interval = c("two_sided", "lower", "upper")) {
  interval <- match.arg(interval)
  check_positive(events, "events")
  check_positive(hazard, "hazard")
  check_prob(conf_level, "conf_level")
  tail <- ci_tail(conf_level, interval)
  lim <- hazard * stats::qchisq(c(tail, 1 - tail), 2 * events) / (2 * events)
  ci_limits(hazard, lim[1], lim[2], interval, 0, Inf)
}

#' Sample size for the confidence interval of an exponential hazard rate
#'
#' Smallest number of events whose expected confidence interval is no wider
#' than \code{width}, converted to a number of participants with the event
#' probability.
#'
#' @inheritParams ci_hazard
#' @inheritParams ss_ci_one_mean
#' @param p_event Probability of observing an event; see
#'   \code{\link{event_probability}}. The default of 1 means no censoring.
#'
#' @return A \code{\link{clinss_result}} object, with the required number of
#'   events in \code{events}.
#'
#' @inherit ci_hazard references
#'
#' @examples
#' ss_ci_hazard(width = 0.4, hazard = 1, p_event = 0.8)
#'
#' @export
ss_ci_hazard <- function(width, hazard, p_event = 1, conf_level = 0.95,
                         interval = c("two_sided", "lower", "upper"),
                         dropout = 0) {
  interval <- match.arg(interval)
  check_ci_inputs(width, conf_level, dropout)
  check_proportion(p_event, "p_event")
  if (p_event == 0) stop("`p_event` must be positive.", call. = FALSE)
  ci_at <- function(events) ci_hazard(events, hazard, conf_level, interval)
  events <- smallest_n_ci(ci_at, width, interval, lower = 1L)
  new_ci_result(
    n = c(subjects = as.integer(ceiling(events / p_event - 1e-9))),
    ci = ci_at(events), width = width, conf_level = conf_level,
    interval = interval, target = "the hazard rate",
    method = "Confidence Interval for an Exponential Hazard Rate",
    reference = REF_CI_HAZARD,
    parameters = list(hazard = hazard, p_event = p_event),
    dropout = dropout, events = events)
}
