# survival-one-hazard.R
# One-sample test of an exponential hazard rate against a reference value.
# sqrt(E) * (log(estimated hazard) - log(hazard0)) is approximately standard
# normal under H0, with E the number of events.

#' @keywords internal
REF_ONE_HAZARD <- paste(
  "Jung, S.H. (2013). Randomized Phase II Cancer Clinical Trials.",
  "Chapman & Hall/CRC;",
  "Lawless, J.F. (2003). Statistical Models and Methods for Lifetime Data,",
  "2nd ed. Wiley.")

#' Power of the one-sample test for an exponential hazard rate
#'
#' @param n Number of participants.
#' @param hazard1 Hazard rate expected in the trial.
#' @param hazard0 Reference (historical) hazard rate.
#' @param accrual Length of the uniform accrual period.
#' @param followup Follow-up time after the end of accrual.
#' @param loss Proportion lost to follow-up per unit of time.
#' @param alpha Significance level.
#' @param sides 1 or 2.
#'
#' @return The power as a single numeric value.
#'
#' @references
#' Jung, S.H. (2013). \emph{Randomized Phase II Cancer Clinical Trials}.
#' Chapman & Hall/CRC.
#'
#' @examples
#' power_one_hazard(n = 77, hazard1 = 0.462, hazard0 = 0.693,
#'                  accrual = 77 / 60, followup = 1, alpha = 0.10, sides = 1)
#'
#' @export
power_one_hazard <- function(n, hazard1, hazard0, accrual, followup,
                             loss = 0, alpha = 0.05, sides = 2) {
  check_positive(n, "n")
  check_positive(hazard0, "hazard0")
  check_prob(alpha, "alpha")
  check_sides(sides)
  events <- n * event_probability(hazard1, accrual, followup, loss)
  effect <- sqrt(events) * abs(log(hazard1 / hazard0))
  stats::pnorm(effect - z_alpha(alpha, sides))
}

#' Sample size for one exponential hazard rate against a reference value
#'
#' Smallest number of participants for a single-arm trial that compares an
#' exponential hazard rate with a reference value, with uniform accrual.
#'
#' @inheritParams power_one_hazard
#' @param power Target power.
#' @param dropout Proportion of participants who will not be evaluable, used
#'   to inflate the enrolled size. Use \code{loss} for loss during follow-up.
#'
#' @return A \code{\link{clinss_result}} object, with the expected number of
#'   events in \code{events}.
#'
#' @references
#' Jung, S.H. (2013). \emph{Randomized Phase II Cancer Clinical Trials}.
#' Chapman & Hall/CRC.
#'
#' @examples
#' # Median survival 1.54 years under H0, hazard ratio 0.7
#' h0 <- hazard_rate(median = 1.54)
#' ss_one_hazard(hazard1 = 0.7 * h0, hazard0 = h0, accrual = 1, followup = 2)
#'
#' @export
ss_one_hazard <- function(hazard1, hazard0, accrual, followup, loss = 0,
                          power = 0.90, alpha = 0.05, sides = 2,
                          dropout = 0) {
  check_prob(power, "power")
  check_dropout(dropout)
  if (hazard1 == hazard0) {
    stop("`hazard1` and `hazard0` must differ.", call. = FALSE)
  }
  pw_at <- function(n) {
    power_one_hazard(n, hazard1, hazard0, accrual, followup, loss, alpha,
                     sides)
  }
  n <- smallest_n(function(n) pw_at(n) >= power)
  new_survival_result(
    n = c(subjects = n),
    events = n * event_probability(hazard1, accrual, followup, loss),
    aim = sprintf(paste("to detect a hazard rate of %s against a reference",
                        "value of %s"),
                  format(hazard1, digits = 4), format(hazard0, digits = 4)),
    power_target = power, power_achieved = pw_at(n), alpha = alpha,
    sides = sides, hypothesis = "superiority",
    method = "One-Sample Test for an Exponential Hazard Rate",
    reference = REF_ONE_HAZARD,
    parameters = list(hazard1 = hazard1, hazard0 = hazard0,
                      hr = hazard1 / hazard0, accrual = accrual,
                      followup = followup, loss = loss),
    dropout = dropout)
}
