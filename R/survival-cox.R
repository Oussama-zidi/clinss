# survival-cox.R
# Tests of a hazard ratio with the Cox proportional hazards model, for the
# four hypotheses. log(HR) is estimated with variance 1 / (D * Q1 * Q2),
# where D is the total number of events (Schoenfeld 1983; Chow, Shao and
# Wang 2008, Section 7.3).

#' @keywords internal
REF_COX <- paste(
  "Schoenfeld, D.A. (1983). Sample-size formula for the proportional-hazards",
  "regression model. Biometrics, 39, 499-503;",
  "Chow, S.C., Shao, J., Wang, H. (2008). Sample Size Calculations in",
  "Clinical Research, 2nd ed. Chapman & Hall/CRC, Chapter 7.")

#' Power for a hazard ratio with the Cox model
#'
#' Lower hazards are assumed favourable and the hazard ratio is treatment
#' (group 1) over control (group 2). When higher hazards are favourable (for
#' example time to recovery), give \code{1 / hr} and \code{1 / margin}.
#'
#' @param n1 Sample size in group 1 (treatment).
#' @param n2 Sample size in group 2 (control). Defaults to \code{n1}.
#' @param hr True hazard ratio, group 1 over group 2.
#' @param p_event1,p_event2 Probability of observing an event in each group;
#'   see \code{\link{event_probability}}.
#' @param hypothesis One of \code{"superiority"}, \code{"noninferiority"},
#'   \code{"superiority_margin"}, or \code{"equivalence"}.
#' @param margin Hazard ratio margin. Above 1 for non-inferiority and
#'   equivalence (limits \code{1 / margin} and \code{margin}), below 1 for
#'   superiority by a margin.
#' @param alpha Significance level (one-sided for margin-based hypotheses).
#' @param sides 1 or 2. Used only for \code{hypothesis = "superiority"}.
#'
#' @return The power as a single numeric value.
#'
#' @references
#' Schoenfeld, D.A. (1983). Sample-size formula for the proportional-hazards
#' regression model. \emph{Biometrics}, 39, 499--503.
#'
#' Chow, S.C., Shao, J., Wang, H. (2008). \emph{Sample Size Calculations in
#' Clinical Research}, 2nd ed. Chapman & Hall/CRC. Chapter 7.
#'
#' @examples
#' power_cox(n1 = 320, hr = 0.8, p_event1 = 0.3, p_event2 = 0.5,
#'           hypothesis = "noninferiority", margin = 1.2, alpha = 0.025)
#'
#' @export
power_cox <- function(n1, n2 = n1, hr, p_event1, p_event2,
                      hypothesis = c("superiority", "noninferiority",
                                     "superiority_margin", "equivalence"),
                      margin = NULL,
                      alpha = if (hypothesis == "superiority") 0.05 else 0.025,
                      sides = if (hypothesis == "superiority") 2 else 1) {
  hypothesis <- match.arg(hypothesis)
  check_positive(n1, "n1")
  check_positive(n2, "n2")
  check_prob(p_event1, "p_event1")
  check_prob(p_event2, "p_event2")
  check_prob(alpha, "alpha")
  check_sides(sides)
  check_cox_margin(hr, hypothesis, margin)
  events <- n1 * p_event1 + n2 * p_event2
  info <- sqrt(events * n1 * n2 / (n1 + n2)^2)
  if (hypothesis == "superiority") {
    return(stats::pnorm(abs(log(hr)) * info - z_alpha(alpha, sides)))
  }
  za <- z_alpha(alpha, 1)
  if (hypothesis == "equivalence") {
    p <- stats::pnorm((log(margin) - log(hr)) * info - za) +
      stats::pnorm((log(margin) + log(hr)) * info - za) - 1
    return(max(0, p))
  }
  stats::pnorm((log(margin) - log(hr)) * info - za)
}

#' @keywords internal
check_cox_margin <- function(hr, hypothesis, margin) {
  check_positive(hr, "hr")
  if (hypothesis == "superiority") {
    if (hr == 1) stop("`hr` must differ from 1.", call. = FALSE)
    return(invisible(NULL))
  }
  check_positive(margin, "margin")
  if (hypothesis == "superiority_margin" && margin >= 1) {
    stop("`margin` must be below 1 for superiority by a margin.",
         call. = FALSE)
  }
  if (hypothesis != "superiority_margin" && margin <= 1) {
    stop("`margin` must be above 1 for non-inferiority and equivalence.",
         call. = FALSE)
  }
  if (hr >= margin || (hypothesis == "equivalence" && hr <= 1 / margin)) {
    stop("`hr` must be inside the region defined by `margin`.",
         call. = FALSE)
  }
  invisible(NULL)
}

#' Sample size for a hazard ratio with the Cox model
#'
#' Smallest sample size for superiority, non-inferiority, superiority by a
#' margin, or equivalence of two survival curves on the hazard ratio scale.
#' The hazard rates may change over time as long as their ratio is constant.
#'
#' @inheritParams power_cox
#' @param power Target power.
#' @param ratio Allocation ratio \eqn{n_2 / n_1}.
#' @param dropout Proportion of participants who will not be evaluable, used
#'   to inflate the enrolled size.
#'
#' @return A \code{\link{clinss_result}} object, with the expected number of
#'   events per group in \code{events}.
#'
#' @inherit power_cox references
#'
#' @seealso \code{\link{event_probability}}, \code{\link{ss_logrank}},
#'   \code{\link{ss_logrank_ni}}
#'
#' @examples
#' # Non-inferiority with a hazard ratio margin of 1.3
#' ss_cox(hr = 1, p_event1 = 0.4, p_event2 = 0.4,
#'        hypothesis = "noninferiority", margin = 1.3)
#'
#' # Equivalence within 1/1.35 and 1.35
#' ss_cox(hr = 1, p_event1 = 0.4, p_event2 = 0.7,
#'        hypothesis = "equivalence", margin = 1.35, alpha = 0.05)
#'
#' @export
ss_cox <- function(hr, p_event1, p_event2,
                   hypothesis = c("superiority", "noninferiority",
                                  "superiority_margin", "equivalence"),
                   margin = NULL, power = 0.90,
                   alpha = if (hypothesis == "superiority") 0.05 else 0.025,
                   sides = if (hypothesis == "superiority") 2 else 1,
                   ratio = 1, dropout = 0) {
  hypothesis <- match.arg(hypothesis)
  check_prob(power, "power")
  check_positive(ratio, "ratio")
  check_dropout(dropout)
  if (hypothesis != "superiority") sides <- 1
  pw_at <- function(n1) {
    power_cox(n1, ceiling(ratio * n1), hr, p_event1, p_event2, hypothesis,
              margin, alpha, sides)
  }
  n1 <- smallest_n(function(n) pw_at(n) >= power)
  n2 <- as.integer(ceiling(ratio * n1))
  aim <- switch(hypothesis,
    superiority = sprintf("to detect a hazard ratio of %s", format(hr)),
    noninferiority = sprintf(
      paste("to establish non-inferiority with a hazard ratio margin of %s,",
            "assuming a true hazard ratio of %s"), format(margin),
      format(hr)),
    superiority_margin = sprintf(
      paste("to establish superiority by a hazard ratio margin of %s,",
            "assuming a true hazard ratio of %s"), format(margin),
      format(hr)),
    equivalence = sprintf(
      paste("to establish equivalence within hazard ratio limits of %s and",
            "%s, assuming a true hazard ratio of %s"),
      format(1 / margin, digits = 3), format(margin), format(hr)))
  new_survival_result(
    n = c(`group 1` = n1, `group 2` = n2),
    events = c(`group 1` = n1 * p_event1, `group 2` = n2 * p_event2),
    aim = aim, power_target = power, power_achieved = pw_at(n1),
    alpha = alpha, sides = sides, hypothesis = hypothesis,
    method = "Hazard Ratio Test, Cox Proportional Hazards Model",
    reference = REF_COX,
    parameters = list(hr = hr, margin = margin, p_event1 = p_event1,
                      p_event2 = p_event2, ratio = ratio),
    dropout = dropout)
}
