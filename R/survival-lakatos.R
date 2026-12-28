# survival-lakatos.R
# Logrank test without the proportional hazards assumption: Lakatos (1988).
# The trial is cut into short intervals. In each interval we follow the
# fraction of each group that is still at risk, split between participants
# with the treatment hazard and participants with the control hazard (after
# drop-in or non-compliance), and accumulate the logrank statistic.

#' @keywords internal
REF_LAKATOS <- paste(
  "Lakatos, E. (1988). Sample sizes based on the log-rank statistic in",
  "complex clinical trials. Biometrics, 44, 229-241.")

# Expected value and events per participant for given group 1 proportion q1.
#' @keywords internal
lakatos_model <- function(q1, hazard1, hazard2, accrual, followup, loss1,
                          loss2, noncompliance, dropin, entry, intervals) {
  total <- accrual + followup
  K <- ceiling(total * intervals)
  dt <- total / K
  # value of a per-period input in each interval (last value carried on)
  per_interval <- function(x) {
    period <- floor((seq_len(K) - 1) * dt + 1e-9) + 1
    x[pmin(period, length(x))]
  }
  h1 <- per_interval(hazard1)
  h2 <- per_interval(hazard2)
  # per-period proportions converted to per-interval probabilities
  p_loss1 <- 1 - (1 - per_interval(loss1))^dt
  p_loss2 <- 1 - (1 - per_interval(loss2))^dt
  p_out <- 1 - (1 - per_interval(noncompliance))^dt  # treatment to control
  p_in  <- 1 - (1 - per_interval(dropin))^dt         # control to treatment

  # fraction of participants whose follow-up reaches each interval boundary
  time_left <- pmax(total - (0:K) * dt, 0)
  if (accrual == 0) {
    in_study <- rep(1, K + 1)
  } else if (is.null(entry)) {
    in_study <- pmin(time_left / accrual, 1)
  } else {
    entered <- c(0, cumsum(entry)) / sum(entry)
    periods <- seq(0, accrual, length.out = length(entered))
    in_study <- stats::approx(periods, entered, xout = time_left,
                              rule = 2)$y
  }

  # at-risk fractions: x = treatment hazard, y = control hazard
  x1 <- 1; y1 <- 0      # group 1 starts with the treatment hazard
  x2 <- 0; y2 <- 1      # group 2 starts with the control hazard
  risk1 <- risk2 <- events1 <- events2 <- rate1 <- rate2 <- numeric(K)
  for (k in seq_len(K)) {
    die_t <- 1 - exp(-h1[k] * dt)
    die_c <- 1 - exp(-h2[k] * dt)
    risk1[k] <- q1 * (x1 + y1)
    risk2[k] <- (1 - q1) * (x2 + y2)
    events1[k] <- q1 * (x1 * die_t + y1 * die_c)
    events2[k] <- (1 - q1) * (x2 * die_t + y2 * die_c)
    rate1[k] <- (x1 * h1[k] + y1 * h2[k]) / (x1 + y1)
    rate2[k] <- (x2 * h1[k] + y2 * h2[k]) / (x2 + y2)
    keep <- in_study[k + 1] / in_study[k]
    new_x1 <- x1 * (1 - die_t - p_loss1[k] - p_out[k]) + y1 * p_in[k]
    new_y1 <- y1 * (1 - die_c - p_loss1[k] - p_in[k]) + x1 * p_out[k]
    new_x2 <- x2 * (1 - die_t - p_loss2[k] - p_out[k]) + y2 * p_in[k]
    new_y2 <- y2 * (1 - die_c - p_loss2[k] - p_in[k]) + x2 * p_out[k]
    x1 <- new_x1 * keep; y1 <- new_y1 * keep
    x2 <- new_x2 * keep; y2 <- new_y2 * keep
  }

  phi <- risk1 / risk2          # ratio of the numbers at risk
  theta <- rate1 / rate2        # hazard ratio in the interval
  weight <- (events1 + events2) / sum(events1 + events2)
  gamma <- phi * theta / (1 + phi * theta) - phi / (1 + phi)
  eta <- phi / (1 + phi)^2
  list(drift = sum(weight * gamma) / sqrt(sum(weight * eta)),
       p_event1 = sum(events1) / q1, p_event2 = sum(events2) / (1 - q1))
}

#' Power of the logrank test with non-proportional hazards (Lakatos)
#'
#' Power of the logrank test when hazards, losses, drop-in and
#' non-compliance may change over time, from the Markov model of Lakatos
#' (1988). Time is measured in periods (for example years). Any rate given as
#' a vector has one value per period, and its last value is used for later
#' periods.
#'
#' @param n1 Sample size in group 1 (treatment).
#' @param n2 Sample size in group 2 (control). Defaults to \code{n1}.
#' @param hazard1,hazard2 Hazard rates with the treatment and with the
#'   control, as a single value or one value per period.
#' @param accrual Length of the accrual period (0 when all participants enter
#'   at the start).
#' @param followup Follow-up time after the end of accrual.
#' @param loss1,loss2 Proportion lost to follow-up per period in each group.
#' @param noncompliance Proportion of participants with the treatment hazard
#'   who switch to the control hazard, per period.
#' @param dropin Proportion of participants with the control hazard who
#'   switch to the treatment hazard, per period.
#' @param entry Optional accrual pattern: relative numbers enrolled in
#'   successive equal parts of the accrual period. Uniform when \code{NULL}.
#' @param alpha Significance level.
#' @param sides 1 or 2.
#' @param intervals Number of intervals per period.
#'
#' @return The power as a single numeric value.
#'
#' @references
#' Lakatos, E. (1988). Sample sizes based on the log-rank statistic in
#' complex clinical trials. \emph{Biometrics}, 44, 229--241.
#'
#' @examples
#' # Treatment effect that starts after one year
#' power_logrank_lakatos(n1 = 200, hazard1 = c(0.4, 0.2), hazard2 = 0.4,
#'                       accrual = 1, followup = 2)
#'
#' @export
power_logrank_lakatos <- function(n1, n2 = n1, hazard1, hazard2, accrual,
                                  followup, loss1 = 0, loss2 = 0,
                                  noncompliance = 0, dropin = 0,
                                  entry = NULL, alpha = 0.05, sides = 2,
                                  intervals = 100) {
  check_positive(n1, "n1")
  check_positive(n2, "n2")
  check_prob(alpha, "alpha")
  check_sides(sides)
  check_lakatos(hazard1, hazard2, accrual, followup, loss1, loss2,
                noncompliance, dropin, entry, intervals)
  m <- lakatos_model(n1 / (n1 + n2), hazard1, hazard2, accrual, followup,
                     loss1, loss2, noncompliance, dropin, entry, intervals)
  events <- n1 * m$p_event1 + n2 * m$p_event2
  stats::pnorm(abs(m$drift) * sqrt(events) - z_alpha(alpha, sides))
}

#' @keywords internal
check_lakatos <- function(hazard1, hazard2, accrual, followup, loss1, loss2,
                          noncompliance, dropin, entry, intervals) {
  for (h in list(hazard1, hazard2)) {
    if (!is.numeric(h) || anyNA(h) || any(h <= 0)) {
      stop("`hazard1` and `hazard2` must be positive.", call. = FALSE)
    }
  }
  for (p in list(loss1, loss2, noncompliance, dropin)) {
    if (!is.numeric(p) || anyNA(p) || any(p < 0) || any(p >= 1)) {
      stop("`loss1`, `loss2`, `noncompliance` and `dropin` must be in [0, 1).",
           call. = FALSE)
    }
  }
  check_time(accrual, "accrual")
  check_positive(followup, "followup")
  check_positive(intervals, "intervals")
  if (!is.null(entry) && (!is.numeric(entry) || anyNA(entry) ||
                          any(entry <= 0))) {
    stop("`entry` must contain positive numbers.", call. = FALSE)
  }
}

#' Sample size for the logrank test with non-proportional hazards (Lakatos)
#'
#' Smallest sample size for the logrank test when hazards, losses, drop-in
#' and non-compliance may change over time, from the Markov model of Lakatos
#' (1988).
#'
#' @inheritParams power_logrank_lakatos
#' @param power Target power.
#' @param ratio Allocation ratio \eqn{n_2 / n_1}.
#' @param dropout Proportion of participants who will not be evaluable, used
#'   to inflate the enrolled size.
#'
#' @return A \code{\link{clinss_result}} object, with the expected number of
#'   events per group in \code{events}.
#'
#' @inherit power_logrank_lakatos references
#'
#' @seealso \code{\link{ss_logrank}} for proportional hazards.
#'
#' @examples
#' # Losses, drop-in and non-compliance, constant hazards
#' ss_logrank_lakatos(hazard1 = 0.5, hazard2 = 1, accrual = 0, followup = 2,
#'                    loss1 = 0.03, loss2 = 0.03, noncompliance = 0.04,
#'                    dropin = 0.05)
#'
#' @export
ss_logrank_lakatos <- function(hazard1, hazard2, accrual, followup,
                               loss1 = 0, loss2 = 0, noncompliance = 0,
                               dropin = 0, entry = NULL, power = 0.90,
                               alpha = 0.05, sides = 2, ratio = 1,
                               intervals = 100, dropout = 0) {
  check_prob(power, "power")
  check_positive(ratio, "ratio")
  check_dropout(dropout)
  model <- function(q1) {
    lakatos_model(q1, hazard1, hazard2, accrual, followup, loss1, loss2,
                  noncompliance, dropin, entry, intervals)
  }
  pw_at <- function(n1) {
    power_logrank_lakatos(n1, ceiling(ratio * n1), hazard1, hazard2, accrual,
                          followup, loss1, loss2, noncompliance, dropin,
                          entry, alpha, sides, intervals)
  }
  pw_at(2)  # checks the inputs
  if (abs(model(1 / (1 + ratio))$drift) < 1e-8) {
    stop("The two groups have the same hazards.", call. = FALSE)
  }
  n1 <- smallest_n(function(n) pw_at(n) >= power)
  n2 <- as.integer(ceiling(ratio * n1))
  m <- model(n1 / (n1 + n2))
  show <- function(h) paste(format(h, digits = 3), collapse = ", ")
  new_survival_result(
    n = c(`group 1` = n1, `group 2` = n2),
    events = c(`group 1` = n1 * m$p_event1, `group 2` = n2 * m$p_event2),
    aim = sprintf(paste("to detect a difference between hazard rates of %s",
                        "in group 1 and %s in group 2"),
                  show(hazard1), show(hazard2)),
    power_target = power, power_achieved = pw_at(n1), alpha = alpha,
    sides = sides, hypothesis = "superiority",
    method = "Logrank Test, Non-Proportional Hazards (Lakatos)",
    reference = REF_LAKATOS,
    parameters = list(hazard1 = hazard1, hazard2 = hazard2,
                      accrual = accrual, followup = followup, loss1 = loss1,
                      loss2 = loss2, noncompliance = noncompliance,
                      dropin = dropin, entry = entry, ratio = ratio,
                      intervals = intervals),
    dropout = dropout)
}
