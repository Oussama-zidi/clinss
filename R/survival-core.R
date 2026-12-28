# survival-core.R
# Shared building blocks for time-to-event procedures: hazard rates, event
# probabilities under uniform accrual, and the survival result object.

#' Exponential hazard rate from a median or a survival proportion
#'
#' Converts a median survival time, or the proportion surviving beyond a
#' given time, to the hazard rate of an exponential distribution:
#' \eqn{\lambda = \log(2) / M} or \eqn{\lambda = -\log(S(t)) / t}.
#'
#' @param median Median survival time.
#' @param surv Proportion surviving beyond \code{time} (used when
#'   \code{median} is not given).
#' @param time Time at which \code{surv} applies.
#'
#' @return The hazard rate, per unit of time.
#'
#' @examples
#' hazard_rate(median = 12)
#' hazard_rate(surv = 0.70, time = 2)
#'
#' @export
hazard_rate <- function(median = NULL, surv = NULL, time = NULL) {
  if (!is.null(median)) {
    check_positive(median, "median")
    return(log(2) / median)
  }
  if (is.null(surv) || is.null(time)) {
    stop("Give either `median`, or both `surv` and `time`.", call. = FALSE)
  }
  check_prob(surv, "surv")
  check_positive(time, "time")
  -log(surv) / time
}

#' Probability of observing an event during a trial
#'
#' Probability that a participant has an observed event when participants
#' enter uniformly over the accrual period and are then followed until the
#' end of the trial. Survival and loss to follow-up are exponential:
#' \deqn{P = \frac{\lambda}{\lambda + \eta}\left[1 -
#'   \frac{e^{-(\lambda+\eta) t_f} - e^{-(\lambda+\eta)(t_a+t_f)}}
#'   {(\lambda+\eta) t_a}\right].}
#'
#' @param hazard Event hazard rate \eqn{\lambda}.
#' @param accrual Length of the accrual period \eqn{t_a} (0 when all
#'   participants enter at the start).
#' @param followup Follow-up time \eqn{t_f} after the end of accrual.
#' @param loss Proportion of participants lost to follow-up per unit of time;
#'   the loss hazard is \eqn{\eta = -\log(1 - loss)}.
#'
#' @return The event probability.
#'
#' @references
#' Lachin, J.M., Foulkes, M.A. (1986). Evaluation of sample size and power
#' for analyses of survival with allowance for nonuniform patient entry,
#' losses to follow-up, noncompliance, and stratification.
#' \emph{Biometrics}, 42(3), 507--519.
#'
#' @examples
#' event_probability(hazard = log(2) / 12, accrual = 12, followup = 12)
#'
#' @export
event_probability <- function(hazard, accrual, followup, loss = 0) {
  check_positive(hazard, "hazard")
  check_time(accrual, "accrual")
  check_time(followup, "followup")
  check_loss(loss, "loss")
  if (accrual + followup <= 0) {
    stop("`accrual` + `followup` must be positive.", call. = FALSE)
  }
  eta <- -log(1 - loss)
  total <- hazard + eta
  if (accrual == 0) {
    still_in <- exp(-total * followup)
  } else {
    still_in <- (exp(-total * followup) - exp(-total * (accrual + followup))) /
      (total * accrual)
  }
  hazard / total * (1 - still_in)
}

#' @keywords internal
check_time <- function(x, name) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x < 0) {
    stop(sprintf("`%s` must be a single non-negative number.", name),
         call. = FALSE)
  }
  invisible(x)
}

#' @keywords internal
check_loss <- function(x, name) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x < 0 || x >= 1) {
    stop(sprintf("`%s` must be in [0, 1).", name), call. = FALSE)
  }
  invisible(x)
}

# Result object shared by the survival procedures. `events` is the expected
# number of events and `aim` completes the sentence written by report().
#' @keywords internal
new_survival_result <- function(n, events, aim, power_target, power_achieved,
                                alpha, sides, hypothesis, method, reference,
                                parameters, dropout) {
  res <- new_clinss_result(
    n = n, n_total = as.integer(sum(n)),
    power_target = power_target, power_achieved = power_achieved,
    alpha = alpha, sides = as.integer(sides), hypothesis = hypothesis,
    method = method, reference = reference, parameters = parameters,
    dropout = dropout,
    n_enrolled = if (dropout > 0) {
      as.integer(sum(adjust_dropout(n, dropout)))
    } else NULL,
    endpoint = "survival")
  res$events <- events
  res$aim <- aim
  res
}
