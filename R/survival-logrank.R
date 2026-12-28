# survival-logrank.R
# Logrank test for two groups under proportional hazards.
#   schoenfeld  Schoenfeld (1981, 1983)
#   freedman    Freedman (1982)
#   rubinstein  Rubinstein, Gail and Santner (1981)
# and, in separate functions, the Lachin and Foulkes (1986) method.
#
# Group 1 is the treatment group, group 2 the control group, and the hazard
# ratio is hazard1 / hazard2.

#' @keywords internal
REF_LOGRANK <- c(
  schoenfeld = paste(
    "Schoenfeld, D.A. (1981). The asymptotic properties of nonparametric",
    "tests for comparing survival distributions. Biometrika, 68, 316-319;",
    "Schoenfeld, D.A. (1983). Sample-size formula for the",
    "proportional-hazards regression model. Biometrics, 39, 499-503."),
  freedman = paste(
    "Freedman, L.S. (1982). Tables of the number of patients required in",
    "clinical trials using the logrank test. Statistics in Medicine, 1,",
    "121-129."),
  rubinstein = paste(
    "Rubinstein, L.V., Gail, M.H., Santner, T.J. (1981). Planning the",
    "duration of a comparative clinical trial with loss to follow-up and a",
    "period of continued observation. Journal of Chronic Diseases, 34,",
    "469-479."))

#' @keywords internal
REF_LACHIN <- paste(
  "Lachin, J.M., Foulkes, M.A. (1986). Evaluation of sample size and power",
  "for analyses of survival with allowance for nonuniform patient entry,",
  "losses to follow-up, noncompliance, and stratification. Biometrics, 42,",
  "507-519.")

#' Power of the logrank test under proportional hazards
#'
#' @param n1 Sample size in group 1 (treatment).
#' @param n2 Sample size in group 2 (control). Defaults to \code{n1}.
#' @param hr Hazard ratio, group 1 over group 2.
#' @param p_event1,p_event2 Probability of observing an event in each group;
#'   see \code{\link{event_probability}}.
#' @param alpha Significance level.
#' @param sides 1 or 2.
#' @param method \code{"schoenfeld"}, \code{"freedman"} or
#'   \code{"rubinstein"}.
#'
#' @return The power as a single numeric value.
#'
#' @references
#' Schoenfeld, D.A. (1983). Sample-size formula for the proportional-hazards
#' regression model. \emph{Biometrics}, 39, 499--503.
#'
#' Freedman, L.S. (1982). Tables of the number of patients required in
#' clinical trials using the logrank test. \emph{Statistics in Medicine}, 1,
#' 121--129.
#'
#' Rubinstein, L.V., Gail, M.H., Santner, T.J. (1981). Planning the duration
#' of a comparative clinical trial with loss to follow-up and a period of
#' continued observation. \emph{Journal of Chronic Diseases}, 34, 469--479.
#'
#' @examples
#' power_logrank(n1 = 100, hr = 0.7, p_event1 = 0.5, p_event2 = 0.6)
#'
#' @export
power_logrank <- function(n1, n2 = n1, hr, p_event1, p_event2, alpha = 0.05,
                          sides = 2,
                          method = c("schoenfeld", "freedman",
                                     "rubinstein")) {
  method <- match.arg(method)
  check_positive(n1, "n1")
  check_positive(n2, "n2")
  check_positive(hr, "hr")
  check_prob(p_event1, "p_event1")
  check_prob(p_event2, "p_event2")
  check_prob(alpha, "alpha")
  check_sides(sides)
  d1 <- n1 * p_event1
  d2 <- n2 * p_event2
  d <- d1 + d2
  q1 <- n1 / (n1 + n2)
  q2 <- n2 / (n1 + n2)
  effect <- switch(method,
    schoenfeld = sqrt(d * q1 * q2) * abs(log(hr)),
    freedman   = sqrt(d * q1 * q2) * abs(1 - hr) / (q2 + q1 * hr),
    rubinstein = abs(log(hr)) / sqrt(1 / d1 + 1 / d2))
  stats::pnorm(effect - z_alpha(alpha, sides))
}

#' Sample size for the logrank test under proportional hazards
#'
#' Smallest sample size for comparing two survival curves with the logrank
#' test. The number of events drives the power. It is converted to a number
#' of participants either from the accrual and follow-up times, assuming
#' exponential survival and uniform accrual, or from event probabilities
#' given directly.
#'
#' The three methods give close results for equal group sizes. The Freedman
#' formula is usually the most conservative. The Rubinstein formula uses the
#' number of events expected in each group and is preferable when the group
#' sizes differ.
#'
#' @param hazard1 Hazard rate in group 1 (treatment).
#' @param hazard2 Hazard rate in group 2 (control). See
#'   \code{\link{hazard_rate}} to obtain it from a median or a survival
#'   proportion.
#' @param accrual Length of the uniform accrual period.
#' @param followup Follow-up time after the end of accrual.
#' @param loss1,loss2 Proportion lost to follow-up per unit of time in each
#'   group.
#' @param p_event1,p_event2 Event probabilities, to use instead of
#'   \code{accrual} and \code{followup}.
#' @param power Target power.
#' @param alpha Significance level.
#' @param sides 1 or 2.
#' @param ratio Allocation ratio \eqn{n_2 / n_1}.
#' @param method \code{"schoenfeld"} (default), \code{"freedman"} or
#'   \code{"rubinstein"}.
#' @param dropout Proportion of participants who will not be evaluable, used
#'   to inflate the enrolled size.
#'
#' @return A \code{\link{clinss_result}} object, with the expected number of
#'   events per group in \code{events}.
#'
#' @inherit power_logrank references
#'
#' @seealso \code{\link{ss_cox}} for non-inferiority, superiority by a margin
#'   and equivalence; \code{\link{ss_logrank_lachin}} for non-uniform accrual;
#'   \code{\link{ss_logrank_lakatos}} for non-proportional hazards.
#'
#' @examples
#' # 2-year survival 70% against 50%, 2 years of accrual and of follow-up
#' ss_logrank(hazard1 = hazard_rate(surv = 0.7, time = 2),
#'            hazard2 = hazard_rate(surv = 0.5, time = 2),
#'            accrual = 2, followup = 2)
#'
#' # Event probabilities known, no accrual model (Freedman)
#' ss_logrank(hazard1 = -log(0.75), hazard2 = -log(0.65),
#'            p_event1 = 0.25, p_event2 = 0.35, power = 0.80,
#'            method = "freedman")
#'
#' @export
ss_logrank <- function(hazard1, hazard2, accrual = NULL, followup = NULL,
                       loss1 = 0, loss2 = 0, p_event1 = NULL,
                       p_event2 = NULL, power = 0.90, alpha = 0.05, sides = 2,
                       ratio = 1,
                       method = c("schoenfeld", "freedman", "rubinstein"),
                       dropout = 0) {
  method <- match.arg(method)
  check_positive(hazard1, "hazard1")
  check_positive(hazard2, "hazard2")
  check_prob(power, "power")
  check_positive(ratio, "ratio")
  check_dropout(dropout)
  if (hazard1 == hazard2) {
    stop("`hazard1` and `hazard2` must differ.", call. = FALSE)
  }
  if (is.null(p_event1) || is.null(p_event2)) {
    if (is.null(accrual) || is.null(followup)) {
      stop("Give `accrual` and `followup`, or `p_event1` and `p_event2`.",
           call. = FALSE)
    }
    p_event1 <- event_probability(hazard1, accrual, followup, loss1)
    p_event2 <- event_probability(hazard2, accrual, followup, loss2)
  }
  hr <- hazard1 / hazard2
  pw_at <- function(n1) {
    power_logrank(n1, ceiling(ratio * n1), hr, p_event1, p_event2, alpha,
                  sides, method)
  }
  n1 <- smallest_n(function(n) pw_at(n) >= power)
  n2 <- as.integer(ceiling(ratio * n1))
  label <- c(schoenfeld = "Schoenfeld", freedman = "Freedman",
             rubinstein = "Rubinstein")[[method]]
  new_survival_result(
    n = c(`group 1` = n1, `group 2` = n2),
    events = c(`group 1` = n1 * p_event1, `group 2` = n2 * p_event2),
    aim = sprintf("to detect a hazard ratio of %s", format(hr, digits = 3)),
    power_target = power, power_achieved = pw_at(n1), alpha = alpha,
    sides = sides, hypothesis = "superiority",
    method = sprintf("Logrank Test, Proportional Hazards (%s)", label),
    reference = REF_LOGRANK[[method]],
    parameters = list(hazard1 = hazard1, hazard2 = hazard2, hr = hr,
                      accrual = accrual, followup = followup, loss1 = loss1,
                      loss2 = loss2, p_event1 = p_event1, p_event2 = p_event2,
                      ratio = ratio),
    dropout = dropout)
}

# ---------------------------------------------------------------------------
# Lachin and Foulkes (1986)
# ---------------------------------------------------------------------------

# Event probability with exponential survival, exponential loss and a
# truncated exponential entry distribution over the accrual period.
# `median_entry` is the fraction of the accrual period needed to enrol half
# of the participants (0.5 = uniform entry).
#' @keywords internal
event_probability_entry <- function(hazard, accrual, followup, loss,
                                    median_entry) {
  if (accrual == 0 || median_entry == 0.5) {
    return(event_probability(hazard, accrual, followup, loss))
  }
  # entry density on [0, 1]: g exp(-g u) / (1 - exp(-g))
  half <- function(g) (1 - exp(-g * median_entry)) / (1 - exp(-g)) - 0.5
  g <- if (median_entry < 0.5) {
    stats::uniroot(half, c(1e-6, 500), tol = 1e-10)$root
  } else {
    stats::uniroot(half, c(-500, -1e-6), tol = 1e-10)$root
  }
  total <- hazard - log(1 - loss)
  f <- function(u) {
    entry <- g * exp(-g * u) / (1 - exp(-g))
    entry * exp(-total * (followup + accrual * (1 - u)))
  }
  still_in <- stats::integrate(f, 0, 1, rel.tol = 1e-10)$value
  hazard / total * (1 - still_in)
}

#' Power of the logrank test, Lachin and Foulkes method
#'
#' Power from the difference between two exponential hazard rates, with
#' uniform or non-uniform accrual and exponential loss to follow-up in each
#' group:
#' \deqn{\sqrt{N}|\lambda_1 - \lambda_2| =
#'   z_{\alpha}\sqrt{\phi(\bar\lambda)(Q_1^{-1} + Q_2^{-1})} +
#'   z_{\beta}\sqrt{\phi(\lambda_1)Q_1^{-1} + \phi(\lambda_2)Q_2^{-1}},}
#' where \eqn{\phi(\lambda) = \lambda^2 / P(event)}, \eqn{Q_1} and
#' \eqn{Q_2} are the group proportions and
#' \eqn{\bar\lambda = Q_1\lambda_1 + Q_2\lambda_2}.
#'
#' @param n1 Sample size in group 1 (treatment).
#' @param n2 Sample size in group 2 (control). Defaults to \code{n1}.
#' @param hazard1,hazard2 Hazard rates in groups 1 and 2.
#' @param accrual Length of the accrual period.
#' @param followup Follow-up time after the end of accrual.
#' @param loss1,loss2 Proportion lost to follow-up per unit of time in each
#'   group.
#' @param median_entry Fraction of the accrual period needed to enrol half of
#'   the participants: 0.5 for uniform accrual, more than 0.5 when enrolment
#'   is slow at first, less than 0.5 when it is fast at first.
#' @param alpha Significance level.
#' @param sides 1 or 2.
#'
#' @return The power as a single numeric value.
#'
#' @references
#' Lachin, J.M., Foulkes, M.A. (1986). Evaluation of sample size and power
#' for analyses of survival with allowance for nonuniform patient entry,
#' losses to follow-up, noncompliance, and stratification.
#' \emph{Biometrics}, 42, 507--519.
#'
#' @examples
#' power_logrank_lachin(n1 = 189, hazard1 = 0.2, hazard2 = 0.3, accrual = 3,
#'                      followup = 2, sides = 1)
#'
#' @export
power_logrank_lachin <- function(n1, n2 = n1, hazard1, hazard2, accrual,
                                 followup, loss1 = 0, loss2 = 0,
                                 median_entry = 0.5, alpha = 0.05,
                                 sides = 2) {
  check_positive(n1, "n1")
  check_positive(n2, "n2")
  check_positive(hazard1, "hazard1")
  check_positive(hazard2, "hazard2")
  check_prob(alpha, "alpha")
  check_sides(sides)
  check_median_entry(median_entry)
  phi <- function(h, loss) {
    h^2 / event_probability_entry(h, accrual, followup, loss, median_entry)
  }
  n <- n1 + n2
  q1 <- n1 / n
  q2 <- n2 / n
  pooled <- q1 * hazard1 + q2 * hazard2
  s0 <- sqrt(phi(pooled, loss1) / q1 + phi(pooled, loss2) / q2)
  s1 <- sqrt(phi(hazard1, loss1) / q1 + phi(hazard2, loss2) / q2)
  effect <- sqrt(n) * abs(hazard1 - hazard2)
  stats::pnorm((effect - z_alpha(alpha, sides) * s0) / s1)
}

#' @keywords internal
check_median_entry <- function(x) {
  check_number(x, "median_entry")
  if (x < 0.05 || x > 0.95) {
    stop("`median_entry` must be between 0.05 and 0.95.", call. = FALSE)
  }
  invisible(x)
}

#' Sample size for the logrank test, Lachin and Foulkes method
#'
#' Smallest sample size for comparing two exponential survival curves with
#' uniform or non-uniform accrual and loss to follow-up in each group.
#'
#' @inheritParams power_logrank_lachin
#' @param power Target power.
#' @param ratio Allocation ratio \eqn{n_2 / n_1}.
#' @param dropout Proportion of participants who will not be evaluable, used
#'   to inflate the enrolled size.
#'
#' @return A \code{\link{clinss_result}} object, with the expected number of
#'   events per group in \code{events}.
#'
#' @inherit power_logrank_lachin references
#'
#' @seealso \code{\link{ss_logrank}}
#'
#' @examples
#' ss_logrank_lachin(hazard1 = 0.2, hazard2 = 0.3, accrual = 3, followup = 2,
#'                   loss1 = 0.05, loss2 = 0.05, median_entry = 0.6)
#'
#' @export
ss_logrank_lachin <- function(hazard1, hazard2, accrual, followup, loss1 = 0,
                              loss2 = 0, median_entry = 0.5, power = 0.90,
                              alpha = 0.05, sides = 2, ratio = 1,
                              dropout = 0) {
  check_prob(power, "power")
  check_positive(ratio, "ratio")
  check_dropout(dropout)
  if (hazard1 == hazard2) {
    stop("`hazard1` and `hazard2` must differ.", call. = FALSE)
  }
  pw_at <- function(n1) {
    power_logrank_lachin(n1, ceiling(ratio * n1), hazard1, hazard2, accrual,
                         followup, loss1, loss2, median_entry, alpha, sides)
  }
  n1 <- smallest_n(function(n) pw_at(n) >= power)
  n2 <- as.integer(ceiling(ratio * n1))
  p1 <- event_probability_entry(hazard1, accrual, followup, loss1,
                                median_entry)
  p2 <- event_probability_entry(hazard2, accrual, followup, loss2,
                                median_entry)
  hr <- hazard1 / hazard2
  new_survival_result(
    n = c(`group 1` = n1, `group 2` = n2),
    events = c(`group 1` = n1 * p1, `group 2` = n2 * p2),
    aim = sprintf("to detect a hazard ratio of %s", format(hr, digits = 3)),
    power_target = power, power_achieved = pw_at(n1), alpha = alpha,
    sides = sides, hypothesis = "superiority",
    method = "Logrank Test, Proportional Hazards (Lachin and Foulkes)",
    reference = REF_LACHIN,
    parameters = list(hazard1 = hazard1, hazard2 = hazard2, hr = hr,
                      accrual = accrual, followup = followup, loss1 = loss1,
                      loss2 = loss2, median_entry = median_entry,
                      ratio = ratio),
    dropout = dropout)
}
