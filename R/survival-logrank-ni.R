# survival-logrank-ni.R
# Non-inferiority logrank test of Jung et al. (2005).
# At each event, the chance that it comes from the treatment group is
#   p(HR) = HR * Q1 / (HR * Q1 + Q2)
# when the numbers at risk stay close to the allocation. The test compares
# the observed share of events with p(margin), standardised with the null
# variance p(margin) * (1 - p(margin)).

#' @keywords internal
REF_LOGRANK_NI <- paste(
  "Jung, S.H., Kang, S.J., McCall, L.M., Blumenstein, B. (2005). Sample size",
  "computation for two-sample noninferiority log-rank test. Journal of",
  "Biopharmaceutical Statistics, 15, 969-979.")

#' Power of the non-inferiority logrank test
#'
#' The null hypothesis is a hazard ratio (treatment over control) of at least
#' \code{margin}, which is above 1.
#'
#' @param n1 Sample size in group 1 (treatment).
#' @param n2 Sample size in group 2 (control). Defaults to \code{n1}.
#' @param margin Non-inferiority margin for the hazard ratio, above 1.
#' @param hr True hazard ratio, group 1 over group 2.
#' @param hazard2 Hazard rate in group 2 (control).
#' @param accrual Length of the uniform accrual period.
#' @param followup Follow-up time after the end of accrual.
#' @param loss1,loss2 Proportion lost to follow-up per unit of time in each
#'   group.
#' @param alpha One-sided significance level.
#'
#' @return The power as a single numeric value.
#'
#' @references
#' Jung, S.H., Kang, S.J., McCall, L.M., Blumenstein, B. (2005). Sample size
#' computation for two-sample noninferiority log-rank test. \emph{Journal of
#' Biopharmaceutical Statistics}, 15, 969--979.
#'
#' @examples
#' power_logrank_ni(n1 = 946, margin = 1.3, hazard2 = 0.0446, accrual = 3.8,
#'                  followup = 5, alpha = 0.05)
#'
#' @export
power_logrank_ni <- function(n1, n2 = n1, margin, hr = 1, hazard2, accrual,
                             followup, loss1 = 0, loss2 = 0, alpha = 0.025) {
  check_positive(n1, "n1")
  check_positive(n2, "n2")
  check_cox_margin(hr, "noninferiority", margin)
  check_prob(alpha, "alpha")
  events <- n1 * event_probability(hr * hazard2, accrual, followup, loss1) +
    n2 * event_probability(hazard2, accrual, followup, loss2)
  share <- function(r) r * n1 / (r * n1 + n2)
  p0 <- share(margin)
  p1 <- share(hr)
  za <- z_alpha(alpha, 1)
  stats::pnorm((sqrt(events) * (p0 - p1) - za * sqrt(p0 * (1 - p0))) /
                 sqrt(p1 * (1 - p1)))
}

#' Sample size for the non-inferiority logrank test
#'
#' Smallest sample size to show that the hazard ratio of treatment over
#' control is below \code{margin}, with exponential survival and uniform
#' accrual.
#'
#' @inheritParams power_logrank_ni
#' @param power Target power.
#' @param ratio Allocation ratio \eqn{n_2 / n_1}.
#' @param dropout Proportion of participants who will not be evaluable, used
#'   to inflate the enrolled size.
#'
#' @return A \code{\link{clinss_result}} object, with the expected number of
#'   events per group in \code{events}.
#'
#' @inherit power_logrank_ni references
#'
#' @seealso \code{\link{ss_cox}}
#'
#' @examples
#' ss_logrank_ni(margin = 1.3, hazard2 = 0.0446, accrual = 3.8, followup = 5,
#'               alpha = 0.05)
#'
#' @export
ss_logrank_ni <- function(margin, hr = 1, hazard2, accrual, followup,
                          loss1 = 0, loss2 = 0, power = 0.90, alpha = 0.025,
                          ratio = 1, dropout = 0) {
  check_prob(power, "power")
  check_positive(ratio, "ratio")
  check_dropout(dropout)
  pw_at <- function(n1) {
    power_logrank_ni(n1, ceiling(ratio * n1), margin, hr, hazard2, accrual,
                     followup, loss1, loss2, alpha)
  }
  n1 <- smallest_n(function(n) pw_at(n) >= power)
  n2 <- as.integer(ceiling(ratio * n1))
  p1 <- event_probability(hr * hazard2, accrual, followup, loss1)
  p2 <- event_probability(hazard2, accrual, followup, loss2)
  new_survival_result(
    n = c(`group 1` = n1, `group 2` = n2),
    events = c(`group 1` = n1 * p1, `group 2` = n2 * p2),
    aim = sprintf(
      paste("to establish non-inferiority with a hazard ratio margin of %s,",
            "assuming a true hazard ratio of %s"), format(margin),
      format(hr)),
    power_target = power, power_achieved = pw_at(n1), alpha = alpha,
    sides = 1, hypothesis = "noninferiority",
    method = "Non-Inferiority Logrank Test", reference = REF_LOGRANK_NI,
    parameters = list(margin = margin, hr = hr, hazard1 = hr * hazard2,
                      hazard2 = hazard2, accrual = accrual,
                      followup = followup, loss1 = loss1, loss2 = loss2,
                      ratio = ratio),
    dropout = dropout)
}
