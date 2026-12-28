# ci-means.R
# Confidence intervals for one mean, a stratified mean, paired means and the
# difference between two means.

#' @keywords internal
REF_CI_MEAN <- paste(
  "Hahn, G.J., Meeker, W.Q. (1991). Statistical Intervals. Wiley;",
  "Julious, S.A. (2004). Sample sizes for clinical trials with Normal data.",
  "Statistics in Medicine, 23, 1921-1986.")

#' @keywords internal
REF_CI_STRATA <- paste(
  "Cochran, W.G. (1977). Sampling Techniques, 3rd ed. Wiley, Chapter 5.")

#' @keywords internal
REF_CI_TWO_MEANS <- paste(
  "Zar, J.H. (1984). Biostatistical Analysis, 2nd ed. Prentice-Hall;",
  "Satterthwaite, F.E. (1946). An approximate distribution of estimates of",
  "variance components. Biometrics Bulletin, 2, 110-114.")

#' Expected confidence interval for one mean
#'
#' @param n Sample size.
#' @param sd Standard deviation.
#' @param mean Expected mean. It only moves the interval; the width does not
#'   depend on it.
#' @param known_sd \code{FALSE} (default) for an interval based on the t
#'   distribution, \code{TRUE} for the normal distribution.
#' @param conf_level Confidence level.
#' @param interval \code{"two_sided"}, or \code{"lower"} or \code{"upper"}
#'   for a one-sided limit.
#'
#' @return A named vector with the \code{estimate} and the \code{lower} and
#'   \code{upper} limits.
#'
#' @references
#' Hahn, G.J., Meeker, W.Q. (1991). \emph{Statistical Intervals}. Wiley.
#'
#' @examples
#' ci_one_mean(n = 123, sd = 28)
#'
#' @export
ci_one_mean <- function(n, sd, mean = 0, known_sd = FALSE, conf_level = 0.95,
                        interval = c("two_sided", "lower", "upper")) {
  interval <- match.arg(interval)
  check_positive(n, "n")
  check_positive(sd, "sd")
  check_number(mean, "mean")
  check_prob(conf_level, "conf_level")
  tail <- ci_tail(conf_level, interval)
  q <- if (known_sd) stats::qnorm(1 - tail) else stats::qt(1 - tail, n - 1)
  half <- q * sd / sqrt(n)
  ci_limits(mean, mean - half, mean + half, interval)
}

#' Sample size for the confidence interval of one mean
#'
#' Smallest sample size whose expected confidence interval is no wider than
#' \code{width}.
#'
#' @inheritParams ci_one_mean
#' @param width Target width. For a two-sided interval this is the full
#'   width, upper minus lower limit, so an interval of plus or minus 5 has
#'   width 10. For a one-sided interval it is the distance from the estimate
#'   to the limit.
#' @param dropout Proportion of participants who will not be evaluable, used
#'   to inflate the enrolled size.
#'
#' @return A \code{\link{clinss_result}} object.
#'
#' @details
#' The calculation assumes that the estimate and the standard deviation
#' observed in the trial equal the planned values. The observed interval may
#' be narrower or wider.
#'
#' @inherit ci_one_mean references
#'
#' @seealso \code{\link{ss_one_mean}} for a test of the mean.
#'
#' @examples
#' # 95% interval of plus or minus 5, standard deviation 28
#' ss_ci_one_mean(width = 10, sd = 28)
#'
#' @export
ss_ci_one_mean <- function(width, sd, mean = 0, known_sd = FALSE,
                           conf_level = 0.95,
                           interval = c("two_sided", "lower", "upper"),
                           dropout = 0) {
  interval <- match.arg(interval)
  check_ci_inputs(width, conf_level, dropout)
  ci_at <- function(n) ci_one_mean(n, sd, mean, known_sd, conf_level,
                                   interval)
  n <- smallest_n_ci(ci_at, width, interval)
  new_ci_result(
    n = c(subjects = n), ci = ci_at(n), width = width,
    conf_level = conf_level, interval = interval, target = "the mean",
    method = sprintf("Confidence Interval for One Mean (%s)",
                     if (known_sd) "z" else "t"),
    reference = REF_CI_MEAN,
    parameters = list(mean = mean, sd = sd, known_sd = known_sd),
    dropout = dropout)
}

#' Expected confidence interval for paired means
#'
#' @inheritParams ci_one_mean
#' @param n Number of pairs.
#' @param sd_diff Standard deviation of the within-pair differences. From the
#'   endpoint standard deviation \eqn{\sigma} and the within-pair correlation
#'   \eqn{\rho} it is \eqn{\sigma\sqrt{2(1 - \rho)}}.
#' @param mean_diff Expected mean difference. It only moves the interval.
#'
#' @inherit ci_one_mean return references
#'
#' @examples
#' ci_paired_means(n = 42, sd_diff = 9.6)
#'
#' @export
ci_paired_means <- function(n, sd_diff, mean_diff = 0, known_sd = FALSE,
                            conf_level = 0.95,
                            interval = c("two_sided", "lower", "upper")) {
  ci_one_mean(n, sd_diff, mean_diff, known_sd, conf_level,
              match.arg(interval))
}

#' Sample size for the confidence interval of paired means
#'
#' Smallest number of pairs whose expected confidence interval for the mean
#' difference is no wider than \code{width}.
#'
#' @inheritParams ci_paired_means
#' @inheritParams ss_ci_one_mean
#'
#' @inherit ss_ci_one_mean return details references
#'
#' @examples
#' ss_ci_paired_means(width = 6, sd_diff = 9.6)
#'
#' @export
ss_ci_paired_means <- function(width, sd_diff, mean_diff = 0,
                               known_sd = FALSE, conf_level = 0.95,
                               interval = c("two_sided", "lower", "upper"),
                               dropout = 0) {
  interval <- match.arg(interval)
  check_ci_inputs(width, conf_level, dropout)
  ci_at <- function(n) ci_paired_means(n, sd_diff, mean_diff, known_sd,
                                       conf_level, interval)
  n <- smallest_n_ci(ci_at, width, interval)
  new_ci_result(
    n = c(pairs = n), ci = ci_at(n), width = width, conf_level = conf_level,
    interval = interval, target = "the mean difference",
    method = sprintf("Confidence Interval for Paired Means (%s)",
                     if (known_sd) "z" else "t"),
    reference = REF_CI_MEAN,
    parameters = list(mean_diff = mean_diff, sd_diff = sd_diff,
                      known_sd = known_sd),
    dropout = dropout)
}

#' Expected confidence interval for the difference between two means
#'
#' @inheritParams ci_one_mean
#' @param n1,n2 Sample sizes in groups 1 and 2.
#' @param sd1,sd2 Standard deviations in groups 1 and 2.
#' @param diff Expected difference, group 1 minus group 2. It only moves the
#'   interval.
#' @param equal_var \code{TRUE} (default) for the pooled t interval,
#'   \code{FALSE} for the Welch interval with Satterthwaite degrees of
#'   freedom.
#'
#' @inherit ci_one_mean return
#'
#' @references
#' Zar, J.H. (1984). \emph{Biostatistical Analysis}, 2nd ed. Prentice-Hall.
#'
#' Satterthwaite, F.E. (1946). An approximate distribution of estimates of
#' variance components. \emph{Biometrics Bulletin}, 2, 110--114.
#'
#' @examples
#' ci_two_means(n1 = 97, sd1 = 32, sd2 = 38, equal_var = FALSE)
#'
#' @export
ci_two_means <- function(n1, n2 = n1, sd1, sd2 = sd1, diff = 0,
                         equal_var = TRUE, conf_level = 0.95,
                         interval = c("two_sided", "lower", "upper")) {
  interval <- match.arg(interval)
  check_positive(n1, "n1")
  check_positive(n2, "n2")
  check_positive(sd1, "sd1")
  check_positive(sd2, "sd2")
  check_number(diff, "diff")
  check_prob(conf_level, "conf_level")
  v1 <- sd1^2 / n1
  v2 <- sd2^2 / n2
  if (equal_var) {
    df <- n1 + n2 - 2
    pooled <- ((n1 - 1) * sd1^2 + (n2 - 1) * sd2^2) / df
    se <- sqrt(pooled * (1 / n1 + 1 / n2))
  } else {
    df <- (v1 + v2)^2 / (v1^2 / (n1 - 1) + v2^2 / (n2 - 1))
    se <- sqrt(v1 + v2)
  }
  half <- stats::qt(1 - ci_tail(conf_level, interval), df) * se
  ci_limits(diff, diff - half, diff + half, interval)
}

#' Sample size for the confidence interval of the difference between two means
#'
#' Smallest sample size whose expected confidence interval is no wider than
#' \code{width}.
#'
#' @inheritParams ci_two_means
#' @inheritParams ss_ci_one_mean
#' @param ratio Allocation ratio \eqn{n_2 / n_1}.
#'
#' @inherit ss_ci_one_mean return details
#' @inherit ci_two_means references
#'
#' @seealso \code{\link{ss_two_means}} for a test of the difference.
#'
#' @examples
#' ss_ci_two_means(width = 20, sd1 = 32, sd2 = 38, equal_var = FALSE)
#'
#' @export
ss_ci_two_means <- function(width, sd1, sd2 = sd1, diff = 0,
                            equal_var = TRUE, conf_level = 0.95,
                            interval = c("two_sided", "lower", "upper"),
                            ratio = 1, dropout = 0) {
  interval <- match.arg(interval)
  check_ci_inputs(width, conf_level, dropout)
  check_positive(ratio, "ratio")
  size2 <- function(n1) max(2, ceiling(ratio * n1))
  ci_at <- function(n1) ci_two_means(n1, size2(n1), sd1, sd2, diff,
                                     equal_var, conf_level, interval)
  n1 <- smallest_n_ci(ci_at, width, interval)
  new_ci_result(
    n = c(`group 1` = n1, `group 2` = as.integer(size2(n1))),
    ci = ci_at(n1), width = width, conf_level = conf_level,
    interval = interval, target = "the difference between two means",
    method = sprintf(
      "Confidence Interval for the Difference Between Two Means (%s)",
      if (equal_var) "pooled t" else "Welch t"),
    reference = REF_CI_TWO_MEANS,
    parameters = list(diff = diff, sd1 = sd1, sd2 = sd2,
                      equal_var = equal_var, ratio = ratio),
    dropout = dropout)
}

# ---------------------------------------------------------------------------
# Stratified mean
# ---------------------------------------------------------------------------

#' Expected confidence interval for a mean in a stratified design
#'
#' Interval for the overall mean when a random sample is drawn in each
#' stratum. The estimate weights each stratum by its population size, and the
#' variance includes the finite population correction:
#' \deqn{V = \sum_h W_h^2 \left(\frac{1}{n_h} - \frac{1}{N_h}\right) S_h^2,
#'   \quad W_h = N_h / N.}
#'
#' @inheritParams ci_one_mean
#' @param n Sample size in each stratum.
#' @param stratum_size Population size \eqn{N_h} of each stratum.
#' @param sd Standard deviation in each stratum.
#' @param mean Expected mean in each stratum. It only moves the interval.
#'
#' @inherit ci_one_mean return
#'
#' @references
#' Cochran, W.G. (1977). \emph{Sampling Techniques}, 3rd ed. Wiley.
#' Chapter 5.
#'
#' @examples
#' ci_stratified_mean(n = c(215, 269, 193),
#'                    stratum_size = c(14257, 18632, 10908),
#'                    sd = c(10, 15, 20))
#'
#' @export
ci_stratified_mean <- function(n, stratum_size, sd,
                               mean = rep(0, length(sd)), conf_level = 0.95,
                               interval = c("two_sided", "lower", "upper")) {
  interval <- match.arg(interval)
  check_strata(n, stratum_size, sd, mean)
  check_prob(conf_level, "conf_level")
  if (any(sd <= 0)) stop("`sd` must be positive.", call. = FALSE)
  W <- stratum_size / sum(stratum_size)
  se <- sqrt(sum(W^2 * (1 / n - 1 / stratum_size) * sd^2))
  half <- stats::qnorm(1 - ci_tail(conf_level, interval)) * se
  estimate <- sum(W * mean)
  ci_limits(estimate, estimate - half, estimate + half, interval)
}

#' @keywords internal
check_strata <- function(n, stratum_size, ...) {
  values <- list(n, stratum_size, ...)
  if (length(unique(lengths(values))) != 1L ||
      !all(vapply(values, is.numeric, TRUE)) || anyNA(unlist(values))) {
    stop("Give one number per stratum for every stratum input.",
         call. = FALSE)
  }
  if (any(stratum_size <= 1) || any(n < 1) || any(n > stratum_size)) {
    stop("Stratum samples must be between 1 and the stratum size.",
         call. = FALSE)
  }
}

# Share of the sample taken in each stratum. `spread` is the standard
# deviation in the stratum, used by the optimal (Neyman) allocation.
#' @keywords internal
strata_share <- function(allocation, stratum_size, spread) {
  share <- switch(allocation,
    proportional = stratum_size,
    optimal = stratum_size * spread,
    equal = rep(1, length(stratum_size)))
  share / sum(share)
}

# Stratum sample sizes for a total of n (rounded up, never above the size of
# the stratum).
#' @keywords internal
strata_n <- function(n, share, stratum_size) {
  pmin(pmax(ceiling(n * share - 1e-9), 1), stratum_size)
}

#' Sample size for the confidence interval of a mean in a stratified design
#'
#' Smallest total sample size whose expected confidence interval for the
#' overall mean is no wider than \code{width}. Stratum sizes are rounded up.
#'
#' @inheritParams ci_stratified_mean
#' @inheritParams ss_ci_one_mean
#' @param allocation \code{"proportional"} to the stratum sizes (default),
#'   \code{"optimal"} (Neyman allocation, proportional to the stratum size
#'   times its standard deviation), or \code{"equal"}.
#'
#' @return A \code{\link{clinss_result}} object, with the sample size per
#'   stratum in \code{tables$strata}.
#'
#' @inherit ci_stratified_mean references
#'
#' @examples
#' ss_ci_stratified_mean(width = 6, sd = c(10, 15, 20, 30),
#'                       stratum_size = c(14000, 18000, 6000, 10000))
#'
#' @export
ss_ci_stratified_mean <- function(width, stratum_size, sd,
                                  mean = rep(0, length(sd)),
                                  allocation = c("proportional", "optimal",
                                                 "equal"),
                                  conf_level = 0.95,
                                  interval = c("two_sided", "lower",
                                               "upper"),
                                  dropout = 0) {
  interval <- match.arg(interval)
  allocation <- match.arg(allocation)
  check_ci_inputs(width, conf_level, dropout)
  check_strata(stratum_size, stratum_size, sd, mean)
  share <- strata_share(allocation, stratum_size, sd)
  ci_at <- function(n) ci_stratified_mean(strata_n(n, share, stratum_size),
                                          stratum_size, sd, mean, conf_level,
                                          interval)
  n <- smallest_n_ci(ci_at, width, interval, lower = length(sd))
  n_h <- as.integer(strata_n(n, share, stratum_size))
  res <- new_ci_result(
    n = c(subjects = sum(n_h)), ci = ci_at(n), width = width,
    conf_level = conf_level, interval = interval, target = "the mean",
    method = sprintf(
      "Confidence Interval for a Stratified Mean (%s allocation)",
      allocation),
    reference = REF_CI_STRATA,
    parameters = list(stratum_size = stratum_size, sd = sd, mean = mean,
                      allocation = allocation),
    dropout = dropout)
  res$tables <- list(strata = data.frame(
    stratum = seq_along(sd), stratum_size = stratum_size, sd = sd, n = n_h))
  res
}
