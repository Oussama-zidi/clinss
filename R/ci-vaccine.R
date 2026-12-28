# ci-vaccine.R
# Confidence intervals for vaccine efficacy (O'Neill 1988).
#   cohort design        efficacy = 1 - ratio of the attack rates
#   case-control design  efficacy = 1 - odds ratio of vaccination
# With the logarithm method these are the calculations used by the World
# Health Organization for vaccine effectiveness studies.

#' @keywords internal
REF_CI_VACCINE <- paste(
  "O'Neill, R.T. (1988). On sample sizes to estimate the protective efficacy",
  "of a vaccine. Statistics in Medicine, 7, 1279-1288;",
  "World Health Organization (2021). Evaluation of COVID-19 vaccine",
  "effectiveness: interim guidance, 17 March 2021.")

#' @keywords internal
check_ve <- function(ve) {
  check_number(ve, "ve")
  if (ve >= 1) stop("`ve` must be below 1.", call. = FALSE)
  invisible(ve)
}

# An upper limit for the ratio is a lower limit for the efficacy.
#' @keywords internal
ve_limits <- function(ve, ratio_lim, interval) {
  ci_limits(ve, 1 - ratio_lim[2], 1 - ratio_lim[1], interval, -Inf, 1)
}

#' Expected confidence interval for vaccine efficacy, cohort design
#'
#' Vaccine efficacy is one minus the ratio of the attack rate in vaccinated
#' participants to the attack rate in unvaccinated participants.
#'
#' @inheritParams ci_one_mean
#' @param n1 Number of vaccinated participants.
#' @param n2 Number of unvaccinated participants.
#' @param ve Expected vaccine efficacy, for example 0.70.
#' @param attack_rate Expected attack rate in unvaccinated participants.
#' @param method Interval for the ratio of attack rates: \code{"log"}
#'   (default, O'Neill), \code{"log_half"}, \code{"mn"}, \code{"fm"} or
#'   \code{"gn"}. See \code{\link{ci_ratio_proportions}}.
#'
#' @inherit ci_one_mean return
#'
#' @references
#' O'Neill, R.T. (1988). On sample sizes to estimate the protective efficacy
#' of a vaccine. \emph{Statistics in Medicine}, 7, 1279--1288.
#'
#' World Health Organization (2021). \emph{Evaluation of COVID-19 vaccine
#' effectiveness: interim guidance}, 17 March 2021.
#'
#' @examples
#' ci_ve_cohort(n1 = 14224, ve = 0.80, attack_rate = 0.005)
#'
#' @export
ci_ve_cohort <- function(n1, n2 = n1, ve, attack_rate, conf_level = 0.95,
                         interval = c("two_sided", "lower", "upper"),
                         method = c("log", "log_half", "mn", "fm", "gn")) {
  interval <- match.arg(interval)
  method <- match.arg(method)
  check_positive(n1, "n1")
  check_positive(n2, "n2")
  check_ve(ve)
  check_prob(attack_rate, "attack_rate")
  check_prob(conf_level, "conf_level")
  p1 <- (1 - ve) * attack_rate
  if (p1 >= 1) {
    stop("`ve` is too low for this `attack_rate`.", call. = FALSE)
  }
  q <- stats::qnorm(1 - ci_tail(conf_level, interval))
  ve_limits(ve, ratio_limits(n1, n2, p1, attack_rate, q, method), interval)
}

#' Sample size for vaccine efficacy, cohort design
#'
#' Smallest number of vaccinated and unvaccinated participants whose expected
#' confidence interval for vaccine efficacy is no wider than \code{width}.
#'
#' @inheritParams ci_ve_cohort
#' @inheritParams ss_ci_one_mean
#' @param ratio Number of unvaccinated participants per vaccinated
#'   participant.
#'
#' @return A \code{\link{clinss_result}} object, with the expected number of
#'   cases per group in \code{events}.
#'
#' @inherit ci_ve_cohort references
#'
#' @examples
#' # Efficacy 70 percent within plus or minus 10 points, attack rate 5 percent
#' ss_ci_ve_cohort(width = 0.20, ve = 0.70, attack_rate = 0.05)
#'
#' @export
ss_ci_ve_cohort <- function(width, ve, attack_rate, conf_level = 0.95,
                            interval = c("two_sided", "lower", "upper"),
                            method = c("log", "log_half", "mn", "fm", "gn"),
                            ratio = 1, dropout = 0) {
  interval <- match.arg(interval)
  method <- match.arg(method)
  check_ci_inputs(width, conf_level, dropout)
  check_positive(ratio, "ratio")
  size2 <- function(n1) max(2, ceiling(ratio * n1))
  ci_at <- function(n1) ci_ve_cohort(n1, size2(n1), ve, attack_rate,
                                     conf_level, interval, method)
  n1 <- smallest_n_ci(ci_at, width, interval)
  n2 <- as.integer(size2(n1))
  new_ci_result(
    n = c(vaccinated = n1, unvaccinated = n2), ci = ci_at(n1), width = width,
    conf_level = conf_level, interval = interval,
    target = "vaccine efficacy",
    method = sprintf(
      "Confidence Interval for Vaccine Efficacy, Cohort Design (%s)",
      RATIO_LABELS[[method]]),
    reference = REF_CI_VACCINE,
    parameters = list(ve = ve, attack_rate = attack_rate, ratio = ratio,
                      method = method),
    dropout = dropout,
    events = c(vaccinated = n1 * (1 - ve) * attack_rate,
               unvaccinated = n2 * attack_rate))
}

# Restricted estimates of (p1, p2) when the odds ratio is x: root of a
# quadratic (Miettinen and Nurminen 1985).
#' @keywords internal
restricted_odds <- function(p1, p2, n1, n2, x) {
  cases <- n1 * p1 + n2 * p2
  a <- n2 * (x - 1)
  b <- n1 * x + n2 - cases * (x - 1)
  p2t <- if (abs(x - 1) < 1e-10) {
    cases / (n1 + n2)
  } else {
    (-b + sqrt(b^2 + 4 * a * cases)) / (2 * a)
  }
  c(p2t * x / (1 + p2t * (x - 1)), p2t)
}

#' @keywords internal
odds_ratio_limits <- function(n1, n2, p1, p2, q, method) {
  center <- log(p1 * (1 - p2) / (p2 * (1 - p1)))
  if (method %in% c("log", "log_half")) {
    cells <- c(n1 * p1, n1 * (1 - p1), n2 * p2, n2 * (1 - p2))
    if (method == "log_half") {
      cells <- cells + 0.5
      center <- log(cells[1] * cells[4] / (cells[2] * cells[3]))
    }
    return(exp(center + c(-1, 1) * q * sqrt(sum(1 / cells))))
  }
  score <- function(log_x) {
    pt <- restricted_odds(p1, p2, n1, n2, exp(log_x))
    info <- 1 / (n1 * pt[1] * (1 - pt[1])) + 1 / (n2 * pt[2] * (1 - pt[2]))
    if (method == "mn") info <- info * (n1 + n2 - 1) / (n1 + n2)
    n1 * (p1 - pt[1]) * sqrt(info)
  }
  exp(score_limits(score, center, q, center - 12, center + 12))
}

#' Expected confidence interval for vaccine efficacy, case-control design
#'
#' Vaccine efficacy is one minus the odds ratio of vaccination in cases
#' relative to controls. The calculation applies to unmatched case-control
#' and test-negative designs.
#'
#' @inheritParams ci_one_mean
#' @param n1 Number of cases.
#' @param n2 Number of controls.
#' @param ve Expected vaccine efficacy, for example 0.70.
#' @param coverage Expected vaccination coverage among controls.
#' @param method Interval for the odds ratio: \code{"log"} (default,
#'   O'Neill), \code{"log_half"} (after adding 1/2 to each cell),
#'   \code{"mn"} (Miettinen-Nurminen score) or \code{"fm"}
#'   (Farrington-Manning score).
#'
#' @inherit ci_one_mean return
#' @inherit ci_ve_cohort references
#'
#' @examples
#' ci_ve_case_control(n1 = 281, n2 = 1124, ve = 0.80, coverage = 0.20)
#'
#' @export
ci_ve_case_control <- function(n1, n2 = n1, ve, coverage, conf_level = 0.95,
                               interval = c("two_sided", "lower", "upper"),
                               method = c("log", "log_half", "mn", "fm")) {
  interval <- match.arg(interval)
  method <- match.arg(method)
  check_positive(n1, "n1")
  check_positive(n2, "n2")
  check_ve(ve)
  check_prob(coverage, "coverage")
  check_prob(conf_level, "conf_level")
  p1 <- cases_coverage(ve, coverage)
  q <- stats::qnorm(1 - ci_tail(conf_level, interval))
  ve_limits(ve, odds_ratio_limits(n1, n2, p1, coverage, q, method), interval)
}

# Vaccination coverage among cases implied by the efficacy.
#' @keywords internal
cases_coverage <- function(ve, coverage) {
  coverage * (1 - ve) / (1 - coverage * ve)
}

#' Sample size for vaccine efficacy, case-control design
#'
#' Smallest number of cases, with \code{ratio} controls per case, whose
#' expected confidence interval for vaccine efficacy is no wider than
#' \code{width}. It applies to unmatched case-control and test-negative
#' designs.
#'
#' @inheritParams ci_ve_case_control
#' @inheritParams ss_ci_one_mean
#' @param ratio Number of controls per case.
#'
#' @return A \code{\link{clinss_result}} object.
#'
#' @inherit ci_ve_cohort references
#'
#' @examples
#' # Efficacy 70 percent within plus or minus 10 points, half of the controls
#' # vaccinated, two controls per case
#' ss_ci_ve_case_control(width = 0.20, ve = 0.70, coverage = 0.50, ratio = 2)
#'
#' @export
ss_ci_ve_case_control <- function(width, ve, coverage, conf_level = 0.95,
                                  interval = c("two_sided", "lower",
                                               "upper"),
                                  method = c("log", "log_half", "mn", "fm"),
                                  ratio = 1, dropout = 0) {
  interval <- match.arg(interval)
  method <- match.arg(method)
  check_ci_inputs(width, conf_level, dropout)
  check_positive(ratio, "ratio")
  size2 <- function(n1) max(2, ceiling(ratio * n1))
  ci_at <- function(n1) ci_ve_case_control(n1, size2(n1), ve, coverage,
                                           conf_level, interval, method)
  n1 <- smallest_n_ci(ci_at, width, interval)
  new_ci_result(
    n = c(cases = n1, controls = as.integer(size2(n1))), ci = ci_at(n1),
    width = width, conf_level = conf_level, interval = interval,
    target = "vaccine efficacy",
    method = sprintf(
      "Confidence Interval for Vaccine Efficacy, Case-Control Design (%s)",
      RATIO_LABELS[[method]]),
    reference = REF_CI_VACCINE,
    parameters = list(ve = ve, coverage = coverage,
                      coverage_cases = cases_coverage(ve, coverage),
                      ratio = ratio, method = method),
    dropout = dropout)
}
