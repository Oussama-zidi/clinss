# survival-paired.R
# Paired survival data (two eyes, matched pairs): logrank test (Jung 2008)
# and test of the difference between Kaplan-Meier curves (Su et al. 2014).
#
# Both statistics are integrals of the two cumulative hazard processes with
# weights k1(t) and k2(t), so their variance per pair is
#   v1 + v2 - 2 * v12
# with vj the integral of kj(t)^2 G(t) Sj(t) hazard_j and v12 the covariance
# created by the dependence within pairs. G(t) is the chance of not being
# censored before t.
#
# The pairs follow the positive stable frailty model of Hougaard (1986):
#   S(s, t) = exp(-((h1 s)^(1/theta) + (h2 t)^(1/theta))^theta).

#' @keywords internal
REF_PAIRED_LOGRANK <- paste(
  "Jung, S.H. (2008). Sample size calculation for the weighted rank",
  "statistics with paired survival data. Statistics in Medicine, 27,",
  "3350-3365.")

#' @keywords internal
REF_PAIRED_KM <- paste(
  "Su, P.F., Li, C.I., Shyr, Y. (2014). Sample size determination for paired",
  "right-censored data based on the difference of Kaplan-Meier estimates.",
  "Computational Statistics and Data Analysis, 74, 39-51.")

#' Within-pair correlation of the positive stable frailty model
#'
#' Correlation between the two exponential survival times of a pair as a
#' function of the frailty parameter \eqn{\theta}:
#' \eqn{\rho = (2 + 4\theta) B(\theta + 1, \theta + 1) - 1}. A value of
#' \eqn{\theta} close to 1 means nearly independent times, a value close to 0
#' nearly identical times.
#'
#' @param theta Frailty parameter in (0, 1).
#'
#' @return The correlation.
#'
#' @references
#' Hougaard, P. (1986). A class of multivariate failure time distributions.
#' \emph{Biometrika}, 73, 671--678.
#'
#' @examples
#' frailty_correlation(0.3)
#'
#' @export
frailty_correlation <- function(theta) {
  check_prob(theta, "theta")
  (2 + 4 * theta) * beta(theta + 1, theta + 1) - 1
}

# Mean and variance per pair of the paired statistics.
#' @keywords internal
paired_moments <- function(hazard1, hazard2, theta, accrual, followup, loss,
                           test, grid = 500) {
  end <- accrual + followup
  # not yet censored at time t: administrative part, then with loss
  admin <- function(t) {
    if (accrual == 0) return(as.numeric(t < end))
    pmin(1, pmax(0, (end - t) / accrual))
  }
  G  <- function(t) admin(t) * (1 - loss)^t
  S1 <- function(t) exp(-hazard1 * t)
  S2 <- function(t) exp(-hazard2 * t)

  # midpoint rule over the trial duration
  n_time <- 20000
  time <- (seq_len(n_time) - 0.5) / n_time * end
  integral <- function(y) sum(y) * end / n_time

  if (test == "logrank") {
    k1 <- function(t) S2(t) / (S1(t) + S2(t))
    k2 <- function(t) S1(t) / (S1(t) + S2(t))
    mu <- (hazard1 - hazard2) *
      integral(G(time) * S1(time) * S2(time) / (S1(time) + S2(time)))
  } else {
    # area under the weighted curve after time t, tabulated on a grid
    edge <- seq(0, end, length.out = n_time + 1)
    area_after <- function(S) {
      piece <- admin(time) * S(time) * end / n_time
      rev(cumsum(c(0, rev(piece))))
    }
    area1 <- stats::approxfun(edge, area_after(S1))
    area2 <- stats::approxfun(edge, area_after(S2))
    k1 <- function(t) area1(t) / (G(t) * S1(t))
    k2 <- function(t) area2(t) / (G(t) * S2(t))
    mu <- integral(admin(time) * (S1(time) - S2(time)))
  }
  v1 <- hazard1 * integral(k1(time)^2 * G(time) * S1(time))
  v2 <- hazard2 * integral(k2(time)^2 * G(time) * S2(time))

  # Covariance. With h1 s = r w^theta and h2 t = r (1 - w)^theta the joint
  # survival function is exp(-r) and the integrand is smooth in (r, w).
  r_max <- ((hazard1 * end)^(1 / theta) + (hazard2 * end)^(1 / theta))^theta
  mid <- (seq_len(grid) - 0.5) / grid
  r <- rep(mid * r_max, times = grid)
  w <- rep(mid, each = grid)
  s <- r * w^theta / hazard1
  t <- r * (1 - w)^theta / hazard2
  inside <- pmax(s, t) < end
  r <- r[inside]; w <- w[inside]; s <- s[inside]; t <- t[inside]
  dependence <- exp(-r) *
    (theta * r + 1 - theta +
       r * theta * (w * (1 - w))^(theta - 1) *
       (1 - w^(1 - theta) - (1 - w)^(1 - theta)))
  v12 <- sum(k1(s) * k2(t) * G(pmax(s, t)) * dependence) * r_max / grid^2

  list(mean = mu, variance = v1 + v2 - 2 * v12)
}

#' Power for paired survival data
#'
#' Power of a two-group comparison when each pair (for example the two eyes
#' of a participant, or matched participants) gives one survival time per
#' group. Both members of a pair enter together and are censored together.
#'
#' @param n Number of pairs.
#' @param hazard1,hazard2 Hazard rates of the exponential survival times in
#'   groups 1 and 2.
#' @param theta Frailty parameter in (0, 1) of the positive stable model that
#'   links the two times of a pair; \code{\link{frailty_correlation}} gives
#'   the matching correlation.
#' @param accrual Length of the uniform accrual period.
#' @param followup Follow-up time after the end of accrual.
#' @param loss Proportion of pairs lost to follow-up per unit of time.
#' @param test \code{"logrank"} for the paired logrank test (Jung 2008) or
#'   \code{"km"} for the difference between the areas under the Kaplan-Meier
#'   curves (Su et al. 2014). In the second test the difference at time
#'   \eqn{t} is weighted by the proportion of pairs whose planned follow-up
#'   reaches \eqn{t}.
#' @param alpha Significance level.
#' @param sides 1 or 2.
#'
#' @return The power as a single numeric value.
#'
#' @references
#' Jung, S.H. (2008). Sample size calculation for the weighted rank
#' statistics with paired survival data. \emph{Statistics in Medicine}, 27,
#' 3350--3365.
#'
#' Su, P.F., Li, C.I., Shyr, Y. (2014). Sample size determination for paired
#' right-censored data based on the difference of Kaplan-Meier estimates.
#' \emph{Computational Statistics and Data Analysis}, 74, 39--51.
#'
#' Hougaard, P. (1986). A class of multivariate failure time distributions.
#' \emph{Biometrika}, 73, 671--678.
#'
#' @examples
#' power_paired_survival(n = 107, hazard1 = 0.3, hazard2 = 0.5, theta = 0.9,
#'                       accrual = 3, followup = 2)
#'
#' @export
power_paired_survival <- function(n, hazard1, hazard2, theta, accrual,
                                  followup, loss = 0,
                                  test = c("logrank", "km"), alpha = 0.05,
                                  sides = 2) {
  test <- match.arg(test)
  check_positive(n, "n")
  check_paired(hazard1, hazard2, theta, accrual, followup, loss, alpha,
               sides)
  m <- paired_moments(hazard1, hazard2, theta, accrual, followup, loss, test)
  stats::pnorm(sqrt(n) * abs(m$mean) / sqrt(m$variance) -
                 z_alpha(alpha, sides))
}

#' @keywords internal
check_paired <- function(hazard1, hazard2, theta, accrual, followup, loss,
                         alpha, sides) {
  check_positive(hazard1, "hazard1")
  check_positive(hazard2, "hazard2")
  check_prob(theta, "theta")
  check_time(accrual, "accrual")
  check_time(followup, "followup")
  if (accrual + followup <= 0) {
    stop("`accrual` + `followup` must be positive.", call. = FALSE)
  }
  check_loss(loss, "loss")
  check_prob(alpha, "alpha")
  check_sides(sides)
}

#' Sample size for paired survival data
#'
#' Smallest number of pairs for comparing two groups when each pair gives one
#' survival time per group.
#'
#' @inheritParams power_paired_survival
#' @param power Target power.
#' @param dropout Proportion of pairs that will not be evaluable, used to
#'   inflate the enrolled number of pairs.
#'
#' @return A \code{\link{clinss_result}} object. \code{n} is the number of
#'   pairs and \code{events} the expected number of events per group.
#'
#' @inherit power_paired_survival references
#'
#' @examples
#' # Diabetic retinopathy: one eye treated, the other eye as control
#' ss_paired_survival(hazard1 = 0.012, hazard2 = 0.021, theta = 0.3,
#'                    accrual = 0.85, followup = 3)
#'
#' ss_paired_survival(hazard1 = 0.35, hazard2 = 0.5, theta = 0.3,
#'                    accrual = 3, followup = 2, power = 0.80, test = "km")
#'
#' @export
ss_paired_survival <- function(hazard1, hazard2, theta, accrual, followup,
                               loss = 0, test = c("logrank", "km"),
                               power = 0.90, alpha = 0.05, sides = 2,
                               dropout = 0) {
  test <- match.arg(test)
  check_prob(power, "power")
  check_dropout(dropout)
  check_paired(hazard1, hazard2, theta, accrual, followup, loss, alpha,
               sides)
  if (hazard1 == hazard2) {
    stop("`hazard1` and `hazard2` must differ.", call. = FALSE)
  }
  m <- paired_moments(hazard1, hazard2, theta, accrual, followup, loss, test)
  pw_at <- function(n) {
    stats::pnorm(sqrt(n) * abs(m$mean) / sqrt(m$variance) -
                   z_alpha(alpha, sides))
  }
  n <- smallest_n(function(n) pw_at(n) >= power)
  new_survival_result(
    n = c(pairs = n),
    events = c(
      `group 1` = n * event_probability(hazard1, accrual, followup, loss),
      `group 2` = n * event_probability(hazard2, accrual, followup, loss)),
    aim = sprintf(paste("to detect a hazard ratio of %s between paired",
                        "survival times with a within-pair correlation of",
                        "%.2f"),
                  format(hazard1 / hazard2, digits = 3),
                  frailty_correlation(theta)),
    power_target = power, power_achieved = pw_at(n), alpha = alpha,
    sides = sides, hypothesis = "superiority",
    method = if (test == "logrank") {
      "Logrank Test for Paired Survival Data"
    } else {
      "Kaplan-Meier Test for Paired Survival Data"
    },
    reference = if (test == "logrank") REF_PAIRED_LOGRANK else REF_PAIRED_KM,
    parameters = list(hazard1 = hazard1, hazard2 = hazard2,
                      hr = hazard1 / hazard2, theta = theta,
                      correlation = frailty_correlation(theta),
                      accrual = accrual, followup = followup, loss = loss),
    dropout = dropout)
}
