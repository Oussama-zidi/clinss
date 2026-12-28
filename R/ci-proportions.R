# ci-proportions.R
# Confidence intervals for one proportion, a stratified proportion, and the
# difference or ratio of two proportions (independent or paired).

#' @keywords internal
REF_CI_ONE_PROP <- paste(
  "Newcombe, R.G. (1998). Two-sided confidence intervals for the single",
  "proportion: comparison of seven methods. Statistics in Medicine, 17,",
  "857-872;",
  "Fleiss, J.L., Levin, B., Paik, M.C. (2003). Statistical Methods for",
  "Rates and Proportions, 3rd ed. Wiley, Chapter 2.")

#' @keywords internal
REF_CI_DIFF_PROPS <- paste(
  "Newcombe, R.G. (1998). Interval estimation for the difference between",
  "independent proportions: comparison of eleven methods. Statistics in",
  "Medicine, 17, 873-890;",
  "Miettinen, O.S., Nurminen, M. (1985). Comparative analysis of two rates.",
  "Statistics in Medicine, 4, 213-226;",
  "Farrington, C.P., Manning, G. (1990). Statistics in Medicine, 9,",
  "1447-1454;",
  "Gart, J.J., Nam, J. (1990). Approximate interval estimation of the",
  "difference in binomial parameters: correction for skewness and extension",
  "to multiple tables. Biometrics, 46, 637-643.")

#' @keywords internal
REF_CI_RATIO_PROPS <- paste(
  "Katz, D., Baptista, J., Azen, S.P., Pike, M.C. (1978). Obtaining",
  "confidence intervals for the risk ratio in cohort studies. Biometrics,",
  "34, 469-474;",
  "Miettinen, O.S., Nurminen, M. (1985). Comparative analysis of two rates.",
  "Statistics in Medicine, 4, 213-226;",
  "Gart, J.J., Nam, J. (1988). Approximate interval estimation of the ratio",
  "of binomial parameters: a review and corrections for skewness.",
  "Biometrics, 44, 323-338.")

#' @keywords internal
REF_CI_PAIRED_PROPS <- paste(
  "Newcombe, R.G. (1998). Improved confidence intervals for the difference",
  "between binomial proportions based on paired data. Statistics in Medicine,",
  "17, 2635-2650;",
  "Agresti, A., Min, Y. (2005). Simple improved confidence intervals for",
  "comparing matched proportions. Statistics in Medicine, 24, 729-740;",
  "Bonett, D.G., Price, R.M. (2012). Adjusted Wald confidence interval for a",
  "difference of binomial proportions based on paired data. Journal of",
  "Educational and Behavioral Statistics, 37, 479-488.")

# ---------------------------------------------------------------------------
# One proportion
# ---------------------------------------------------------------------------

# Limits for one proportion; q is the normal quantile and tail the
# probability left on each side.
#' @keywords internal
one_prop_limits <- function(n, p, tail, method) {
  q <- stats::qnorm(1 - tail)
  x <- n * p
  if (method == "exact") {
    lower <- if (x <= 0) 0 else stats::qbeta(tail, x, n - x + 1)
    upper <- if (x >= n) 1 else stats::qbeta(1 - tail, x + 1, n - x)
  } else if (method == "wilson") {
    mid <- (2 * x + q^2) / (2 * (n + q^2))
    half <- q * sqrt(q^2 + 4 * x * (1 - p)) / (2 * (n + q^2))
    lower <- mid - half
    upper <- mid + half
  } else if (method == "wilson_cc") {
    low_root <- sqrt(max(0, q^2 - 2 - 1 / n + 4 * p * (n * (1 - p) + 1)))
    upp_root <- sqrt(max(0, q^2 + 2 - 1 / n + 4 * p * (n * (1 - p) - 1)))
    lower <- if (p == 0) 0 else
      (2 * x + q^2 - 1 - q * low_root) / (2 * (n + q^2))
    upper <- if (p == 1) 1 else
      (2 * x + q^2 + 1 + q * upp_root) / (2 * (n + q^2))
  } else {
    half <- q * sqrt(p * (1 - p) / n)
    if (method == "wald_cc") half <- half + 1 / (2 * n)
    lower <- p - half
    upper <- p + half
  }
  c(lower, upper)
}

#' Expected confidence interval for one proportion
#'
#' @inheritParams ci_one_mean
#' @param p Expected proportion. 0 and 1 are allowed for the exact and
#'   Wilson methods.
#' @param method \code{"exact"} (Clopper-Pearson, default), \code{"wilson"}
#'   (score), \code{"wilson_cc"} (score with continuity correction),
#'   \code{"wald"} (simple normal approximation) or \code{"wald_cc"}.
#'
#' @inherit ci_one_mean return
#'
#' @references
#' Newcombe, R.G. (1998). Two-sided confidence intervals for the single
#' proportion: comparison of seven methods. \emph{Statistics in Medicine},
#' 17, 857--872.
#'
#' Fleiss, J.L., Levin, B., Paik, M.C. (2003). \emph{Statistical Methods for
#' Rates and Proportions}, 3rd ed. Wiley. Chapter 2.
#'
#' @examples
#' ci_one_proportion(n = 158, p = 0.10)
#'
#' @export
ci_one_proportion <- function(n, p, conf_level = 0.95,
                              interval = c("two_sided", "lower", "upper"),
                              method = c("exact", "wilson", "wilson_cc",
                                         "wald", "wald_cc")) {
  interval <- match.arg(interval)
  method <- match.arg(method)
  check_positive(n, "n")
  check_proportion(p, "p")
  check_prob(conf_level, "conf_level")
  if (p %in% c(0, 1) && method %in% c("wald", "wald_cc")) {
    stop("Use the exact or Wilson method when `p` is 0 or 1.", call. = FALSE)
  }
  lim <- one_prop_limits(n, p, ci_tail(conf_level, interval), method)
  ci_limits(p, lim[1], lim[2], interval, 0, 1)
}

#' Sample size for the confidence interval of one proportion
#'
#' Smallest sample size whose expected confidence interval is no wider than
#' \code{width}.
#'
#' @inheritParams ci_one_proportion
#' @inheritParams ss_ci_one_mean
#'
#' @return A \code{\link{clinss_result}} object.
#'
#' @details
#' The calculation assumes that the observed proportion equals \code{p}. The
#' observed interval may be narrower or wider. With \code{p = 0} and
#' \code{interval = "upper"}, the function gives the number of participants
#' needed to exclude an event rate of \code{width} when no event is seen.
#'
#' @inherit ci_one_proportion references
#'
#' @seealso \code{\link{ss_one_proportion}} for a test of the proportion.
#'
#' @examples
#' ss_ci_one_proportion(width = 0.10, p = 0.30)
#'
#' # No event among n participants: exclude a rate above 1 percent
#' ss_ci_one_proportion(width = 0.01, p = 0, interval = "upper")
#'
#' @export
ss_ci_one_proportion <- function(width, p, conf_level = 0.95,
                                 interval = c("two_sided", "lower", "upper"),
                                 method = c("exact", "wilson", "wilson_cc",
                                            "wald", "wald_cc"),
                                 dropout = 0) {
  interval <- match.arg(interval)
  method <- match.arg(method)
  check_ci_inputs(width, conf_level, dropout)
  ci_at <- function(n) ci_one_proportion(n, p, conf_level, interval, method)
  n <- smallest_n_ci(ci_at, width, interval)
  label <- c(exact = "Clopper-Pearson", wilson = "Wilson score",
             wilson_cc = "Wilson score, continuity correction",
             wald = "Wald", wald_cc = "Wald, continuity correction")
  new_ci_result(
    n = c(subjects = n), ci = ci_at(n), width = width,
    conf_level = conf_level, interval = interval, target = "the proportion",
    method = sprintf("Confidence Interval for One Proportion (%s)",
                     label[[method]]),
    reference = REF_CI_ONE_PROP, parameters = list(p = p, method = method),
    dropout = dropout)
}

#' Expected confidence interval for a proportion in a stratified design
#'
#' Interval for the overall proportion when a random sample is drawn in each
#' stratum, with the finite population correction:
#' \deqn{V = \sum_h W_h^2 \frac{N_h - n_h}{N_h - 1} \frac{P_h(1-P_h)}{n_h},
#'   \quad W_h = N_h / N.}
#'
#' @inheritParams ci_stratified_mean
#' @param p Expected proportion in each stratum.
#'
#' @inherit ci_one_mean return
#' @inherit ci_stratified_mean references
#'
#' @examples
#' ci_stratified_proportion(n = c(215, 269, 193),
#'                          stratum_size = c(14257, 18632, 10908),
#'                          p = c(0.23, 0.19, 0.12))
#'
#' @export
ci_stratified_proportion <- function(n, stratum_size, p, conf_level = 0.95,
                                     interval = c("two_sided", "lower",
                                                  "upper")) {
  interval <- match.arg(interval)
  check_strata(n, stratum_size, p)
  check_prob(conf_level, "conf_level")
  if (any(p <= 0) || any(p >= 1)) {
    stop("`p` must be strictly between 0 and 1.", call. = FALSE)
  }
  W <- stratum_size / sum(stratum_size)
  se <- sqrt(sum(W^2 * (stratum_size - n) / (stratum_size - 1) *
                   p * (1 - p) / n))
  half <- stats::qnorm(1 - ci_tail(conf_level, interval)) * se
  estimate <- sum(W * p)
  ci_limits(estimate, estimate - half, estimate + half, interval, 0, 1)
}

#' Sample size for the confidence interval of a stratified proportion
#'
#' Smallest total sample size whose expected confidence interval for the
#' overall proportion is no wider than \code{width}. Stratum sizes are
#' rounded up.
#'
#' @inheritParams ci_stratified_proportion
#' @inheritParams ss_ci_stratified_mean
#'
#' @inherit ss_ci_stratified_mean return references
#'
#' @examples
#' ss_ci_stratified_proportion(width = 0.06, p = c(0.25, 0.20, 0.15, 0.10),
#'                             stratum_size = c(14000, 18000, 6000, 10000))
#'
#' @export
ss_ci_stratified_proportion <- function(width, stratum_size, p,
                                        allocation = c("proportional",
                                                       "optimal", "equal"),
                                        conf_level = 0.95,
                                        interval = c("two_sided", "lower",
                                                     "upper"),
                                        dropout = 0) {
  interval <- match.arg(interval)
  allocation <- match.arg(allocation)
  check_ci_inputs(width, conf_level, dropout)
  check_strata(stratum_size, stratum_size, p)
  share <- strata_share(allocation, stratum_size, sqrt(p * (1 - p)))
  ci_at <- function(n) {
    ci_stratified_proportion(strata_n(n, share, stratum_size), stratum_size,
                             p, conf_level, interval)
  }
  n <- smallest_n_ci(ci_at, width, interval, lower = length(p))
  n_h <- as.integer(strata_n(n, share, stratum_size))
  res <- new_ci_result(
    n = c(subjects = sum(n_h)), ci = ci_at(n), width = width,
    conf_level = conf_level, interval = interval, target = "the proportion",
    method = sprintf(
      "Confidence Interval for a Stratified Proportion (%s allocation)",
      allocation),
    reference = REF_CI_STRATA,
    parameters = list(stratum_size = stratum_size, p = p,
                      allocation = allocation),
    dropout = dropout)
  res$tables <- list(strata = data.frame(
    stratum = seq_along(p), stratum_size = stratum_size, p = p, n = n_h))
  res
}

# ---------------------------------------------------------------------------
# Score limits, shared by differences, ratios and odds ratios
# ---------------------------------------------------------------------------

# score(x) is the standardised score statistic for the hypothesis that the
# parameter equals x. It decreases with x and is 0 at the estimate. The
# limits are the values of x where it equals q and -q.
#' @keywords internal
score_limits <- function(score, estimate, q, lowest, highest) {
  solve_for <- function(target, from, to) {
    f <- function(x) score(x) - target
    f_from <- f(from)
    f_to <- f(to)
    if (is.na(f_from) || is.na(f_to) || f_from * f_to > 0) return(NA_real_)
    stats::uniroot(f, c(from, to), tol = 1e-10)$root
  }
  lower <- solve_for(q, lowest, estimate)
  upper <- solve_for(-q, estimate, highest)
  c(if (is.na(lower)) lowest else lower,
    if (is.na(upper)) highest else upper)
}

# Gart-Nam correction of a score statistic z for skewness g.
#' @keywords internal
skew_correct <- function(z, g) {
  if (abs(g) < 1e-8) return(z)
  (-1 + sqrt(max(0, 1 + 4 * (g / 6) * (z + g / 6)))) / (2 * g / 6)
}

# ---------------------------------------------------------------------------
# Difference between two independent proportions
# ---------------------------------------------------------------------------

#' Expected confidence interval for the difference between two proportions
#'
#' @inheritParams ci_one_mean
#' @param n1,n2 Sample sizes in groups 1 and 2.
#' @param p1,p2 Expected proportions in groups 1 and 2. The difference is
#'   \code{p1 - p2}.
#' @param method \code{"newcombe"} (Wilson limits combined, default),
#'   \code{"newcombe_cc"} (with continuity correction), \code{"mn"}
#'   (Miettinen-Nurminen score), \code{"fm"} (Farrington-Manning score),
#'   \code{"gn"} (Gart-Nam score with skewness correction), \code{"wald"}
#'   (Pearson chi-square form) or \code{"wald_cc"} (Yates form).
#'
#' @inherit ci_one_mean return
#'
#' @references
#' Newcombe, R.G. (1998). Interval estimation for the difference between
#' independent proportions: comparison of eleven methods. \emph{Statistics
#' in Medicine}, 17, 873--890.
#'
#' Miettinen, O.S., Nurminen, M. (1985). Comparative analysis of two rates.
#' \emph{Statistics in Medicine}, 4, 213--226.
#'
#' Farrington, C.P., Manning, G. (1990). Test statistics and sample size
#' formulae for comparative binomial trials with null hypothesis of non-zero
#' risk difference or non-unity relative risk. \emph{Statistics in
#' Medicine}, 9, 1447--1454.
#'
#' Gart, J.J., Nam, J. (1990). Approximate interval estimation of the
#' difference in binomial parameters: correction for skewness and extension
#' to multiple tables. \emph{Biometrics}, 46, 637--643.
#'
#' @examples
#' ci_two_proportions(n1 = 100, p1 = 0.6, p2 = 0.4)
#'
#' @export
ci_two_proportions <- function(n1, n2 = n1, p1, p2, conf_level = 0.95,
                               interval = c("two_sided", "lower", "upper"),
                               method = c("newcombe", "newcombe_cc", "mn",
                                          "fm", "gn", "wald", "wald_cc")) {
  interval <- match.arg(interval)
  method <- match.arg(method)
  check_positive(n1, "n1")
  check_positive(n2, "n2")
  check_prob(p1, "p1")
  check_prob(p2, "p2")
  check_prob(conf_level, "conf_level")
  d <- p1 - p2
  tail <- ci_tail(conf_level, interval)
  q <- stats::qnorm(1 - tail)
  if (method %in% c("newcombe", "newcombe_cc")) {
    one <- if (method == "newcombe") "wilson" else "wilson_cc"
    a <- one_prop_limits(n1, p1, tail, one)
    b <- one_prop_limits(n2, p2, tail, one)
    lim <- c(d - sqrt((p1 - a[1])^2 + (b[2] - p2)^2),
             d + sqrt((a[2] - p1)^2 + (p2 - b[1])^2))
  } else if (method %in% c("wald", "wald_cc")) {
    half <- q * sqrt(p1 * (1 - p1) / n1 + p2 * (1 - p2) / n2)
    if (method == "wald_cc") half <- half + (1 / n1 + 1 / n2) / 2
    lim <- c(d - half, d + half)
  } else {
    score <- function(x) {
      pt <- fm_restricted_mle(p1, p2, n1, n2, x)
      pq <- pt * (1 - pt)
      v <- pq[1] / n1 + pq[2] / n2
      if (method == "mn") v <- v * (n1 + n2) / (n1 + n2 - 1)
      z <- (d - x) / sqrt(v)
      if (method == "gn") {
        g <- (pq[1] * (1 - 2 * pt[1]) / n1^2 -
                pq[2] * (1 - 2 * pt[2]) / n2^2) / v^1.5
        z <- skew_correct(z, g)
      }
      unname(z)
    }
    lim <- score_limits(score, d, q, -1 + 1e-6, 1 - 1e-6)
  }
  ci_limits(d, lim[1], lim[2], interval, -1, 1)
}

#' Sample size for the confidence interval of the difference between two
#' proportions
#'
#' Smallest sample size whose expected confidence interval for
#' \code{p1 - p2} is no wider than \code{width}.
#'
#' @inheritParams ci_two_proportions
#' @inheritParams ss_ci_one_mean
#' @param ratio Allocation ratio \eqn{n_2 / n_1}.
#'
#' @return A \code{\link{clinss_result}} object.
#'
#' @inherit ci_two_proportions references
#'
#' @seealso \code{\link{ss_two_proportions}} for a test of the difference.
#'
#' @examples
#' ss_ci_two_proportions(width = 0.20, p1 = 0.6, p2 = 0.4)
#'
#' @export
ss_ci_two_proportions <- function(width, p1, p2, conf_level = 0.95,
                                  interval = c("two_sided", "lower",
                                               "upper"),
                                  method = c("newcombe", "newcombe_cc", "mn",
                                             "fm", "gn", "wald", "wald_cc"),
                                  ratio = 1, dropout = 0) {
  interval <- match.arg(interval)
  method <- match.arg(method)
  check_ci_inputs(width, conf_level, dropout)
  check_positive(ratio, "ratio")
  size2 <- function(n1) max(2, ceiling(ratio * n1))
  ci_at <- function(n1) ci_two_proportions(n1, size2(n1), p1, p2, conf_level,
                                           interval, method)
  n1 <- smallest_n_ci(ci_at, width, interval)
  label <- c(newcombe = "Newcombe", newcombe_cc =
               "Newcombe, continuity correction", mn = "Miettinen-Nurminen",
             fm = "Farrington-Manning", gn = "Gart-Nam", wald = "Wald",
             wald_cc = "Wald, continuity correction")
  new_ci_result(
    n = c(`group 1` = n1, `group 2` = as.integer(size2(n1))),
    ci = ci_at(n1), width = width, conf_level = conf_level,
    interval = interval, target = "the difference between two proportions",
    method = sprintf(paste("Confidence Interval for the Difference Between",
                           "Two Proportions (%s)"), label[[method]]),
    reference = REF_CI_DIFF_PROPS,
    parameters = list(p1 = p1, p2 = p2, ratio = ratio, method = method),
    dropout = dropout)
}

# ---------------------------------------------------------------------------
# Ratio of two independent proportions
# ---------------------------------------------------------------------------

# Restricted estimates of (p1, p2) when p1 / p2 = x: root of a quadratic
# (Farrington and Manning 1990).
#' @keywords internal
restricted_ratio <- function(p1, p2, n1, n2, x) {
  a <- (n1 + n2) * x
  b <- -(n1 * x + n1 * p1 + n2 + n2 * p2 * x)
  cc <- n1 * p1 + n2 * p2
  p2t <- (-b - sqrt(max(0, b^2 - 4 * a * cc))) / (2 * a)
  c(p2t * x, p2t)
}

#' @keywords internal
ratio_limits <- function(n1, n2, p1, p2, q, method) {
  if (method %in% c("log", "log_half")) {
    if (method == "log") {
      center <- log(p1 / p2)
      se <- sqrt((1 - p1) / (n1 * p1) + (1 - p2) / (n2 * p2))
    } else {
      center <- log((n1 * p1 + 0.5) / (n1 + 0.5)) -
        log((n2 * p2 + 0.5) / (n2 + 0.5))
      se <- sqrt(1 / (n1 * p1 + 0.5) - 1 / (n1 + 0.5) +
                   1 / (n2 * p2 + 0.5) - 1 / (n2 + 0.5))
    }
    return(exp(center + c(-1, 1) * q * se))
  }
  score <- function(log_x) {
    x <- exp(log_x)
    pt <- restricted_ratio(p1, p2, n1, n2, x)
    pq <- pt * (1 - pt)
    v <- pq[1] / n1 + x^2 * pq[2] / n2
    if (method == "mn") v <- v * (n1 + n2) / (n1 + n2 - 1)
    z <- (p1 - x * p2) / sqrt(v)
    if (method == "gn") {
      g <- (pq[1] * (1 - 2 * pt[1]) / n1^2 -
              x^3 * pq[2] * (1 - 2 * pt[2]) / n2^2) / v^1.5
      z <- skew_correct(z, g)
    }
    z
  }
  center <- log(p1 / p2)
  exp(score_limits(score, center, q, center - 12, center + 12))
}

#' Expected confidence interval for the ratio of two proportions
#'
#' @inheritParams ci_two_proportions
#' @param p1,p2 Expected proportions in groups 1 and 2. The ratio is
#'   \code{p1 / p2}.
#' @param method \code{"log"} (Katz logarithm interval, default),
#'   \code{"log_half"} (logarithm interval after adding 1/2, Walter),
#'   \code{"mn"} (Miettinen-Nurminen score), \code{"fm"} (Farrington-Manning
#'   score) or \code{"gn"} (Gart-Nam score with skewness correction).
#'
#' @inherit ci_one_mean return
#'
#' @references
#' Katz, D., Baptista, J., Azen, S.P., Pike, M.C. (1978). Obtaining
#' confidence intervals for the risk ratio in cohort studies.
#' \emph{Biometrics}, 34, 469--474.
#'
#' Miettinen, O.S., Nurminen, M. (1985). Comparative analysis of two rates.
#' \emph{Statistics in Medicine}, 4, 213--226.
#'
#' Farrington, C.P., Manning, G. (1990). Test statistics and sample size
#' formulae for comparative binomial trials with null hypothesis of non-zero
#' risk difference or non-unity relative risk. \emph{Statistics in
#' Medicine}, 9, 1447--1454.
#'
#' Gart, J.J., Nam, J. (1988). Approximate interval estimation of the ratio
#' of binomial parameters: a review and corrections for skewness.
#' \emph{Biometrics}, 44, 323--338.
#'
#' @examples
#' ci_ratio_proportions(n1 = 10, n2 = 20, p1 = 0.6, p2 = 0.3, method = "gn")
#'
#' @export
ci_ratio_proportions <- function(n1, n2 = n1, p1, p2, conf_level = 0.95,
                                 interval = c("two_sided", "lower", "upper"),
                                 method = c("log", "log_half", "mn", "fm",
                                            "gn")) {
  interval <- match.arg(interval)
  method <- match.arg(method)
  check_positive(n1, "n1")
  check_positive(n2, "n2")
  check_prob(p1, "p1")
  check_prob(p2, "p2")
  check_prob(conf_level, "conf_level")
  q <- stats::qnorm(1 - ci_tail(conf_level, interval))
  lim <- ratio_limits(n1, n2, p1, p2, q, method)
  ci_limits(p1 / p2, lim[1], lim[2], interval, 0, Inf)
}

#' @keywords internal
RATIO_LABELS <- c(log = "logarithm", log_half = "logarithm + 1/2",
                  mn = "Miettinen-Nurminen", fm = "Farrington-Manning",
                  gn = "Gart-Nam")

#' Sample size for the confidence interval of the ratio of two proportions
#'
#' Smallest sample size whose expected confidence interval for
#' \code{p1 / p2} is no wider than \code{width}.
#'
#' @inheritParams ci_ratio_proportions
#' @inheritParams ss_ci_one_mean
#' @param ratio Allocation ratio \eqn{n_2 / n_1}.
#'
#' @return A \code{\link{clinss_result}} object.
#'
#' @inherit ci_ratio_proportions references
#'
#' @examples
#' ss_ci_ratio_proportions(width = 0.30, p1 = 0.72, p2 = 0.60)
#'
#' @export
ss_ci_ratio_proportions <- function(width, p1, p2, conf_level = 0.95,
                                    interval = c("two_sided", "lower",
                                                 "upper"),
                                    method = c("log", "log_half", "mn", "fm",
                                               "gn"),
                                    ratio = 1, dropout = 0) {
  interval <- match.arg(interval)
  method <- match.arg(method)
  check_ci_inputs(width, conf_level, dropout)
  check_positive(ratio, "ratio")
  size2 <- function(n1) max(2, ceiling(ratio * n1))
  ci_at <- function(n1) ci_ratio_proportions(n1, size2(n1), p1, p2,
                                             conf_level, interval, method)
  n1 <- smallest_n_ci(ci_at, width, interval)
  new_ci_result(
    n = c(`group 1` = n1, `group 2` = as.integer(size2(n1))),
    ci = ci_at(n1), width = width, conf_level = conf_level,
    interval = interval, target = "the ratio of two proportions",
    method = sprintf(
      "Confidence Interval for the Ratio of Two Proportions (%s)",
      RATIO_LABELS[[method]]),
    reference = REF_CI_RATIO_PROPS,
    parameters = list(p1 = p1, p2 = p2, ratio = ratio, method = method),
    dropout = dropout)
}

# ---------------------------------------------------------------------------
# Difference between two paired proportions
# ---------------------------------------------------------------------------

# Cell proportions of the paired 2 x 2 table from the two marginal
# proportions and their correlation.
#' @keywords internal
paired_cells <- function(p1, p2, corr) {
  p11 <- p1 * p2 + corr * sqrt(p1 * (1 - p1) * p2 * (1 - p2))
  cells <- c(p11 = p11, p10 = p1 - p11, p01 = p2 - p11,
             p00 = 1 - p1 - p2 + p11)
  if (any(cells < -1e-12)) {
    stop("`corr` is not possible with these values of `p1` and `p2`.",
         call. = FALSE)
  }
  pmax(cells, 0)
}

#' Expected confidence interval for the difference between two paired
#' proportions
#'
#' Both binary responses come from the same participant or from a matched
#' pair.
#'
#' @inheritParams ci_one_mean
#' @param n Number of pairs.
#' @param p1,p2 Expected proportions for the two responses. The difference
#'   is \code{p1 - p2}.
#' @param corr Within-pair correlation between the two binary responses.
#' @param method \code{"newcombe"} (score, default), \code{"agresti_min"}
#'   (Wald after adding 1/2 to each cell), \code{"bonett_price"} (Wald after
#'   adding 1 to each discordant cell), \code{"wald"} or \code{"wald_cc"}
#'   (continuity correction). The two simple Wald methods are given for
#'   comparison and are not recommended.
#'
#' @inherit ci_one_mean return
#'
#' @references
#' Newcombe, R.G. (1998). Improved confidence intervals for the difference
#' between binomial proportions based on paired data. \emph{Statistics in
#' Medicine}, 17, 2635--2650.
#'
#' Agresti, A., Min, Y. (2005). Simple improved confidence intervals for
#' comparing matched proportions. \emph{Statistics in Medicine}, 24,
#' 729--740.
#'
#' Bonett, D.G., Price, R.M. (2012). Adjusted Wald confidence interval for a
#' difference of binomial proportions based on paired data. \emph{Journal of
#' Educational and Behavioral Statistics}, 37, 479--488.
#'
#' @examples
#' ci_paired_proportions(n = 371, p1 = 0.50, p2 = 0.41, corr = 0.51)
#'
#' @export
ci_paired_proportions <- function(n, p1, p2, corr = 0, conf_level = 0.95,
                                  interval = c("two_sided", "lower",
                                               "upper"),
                                  method = c("newcombe", "agresti_min",
                                             "bonett_price", "wald",
                                             "wald_cc")) {
  interval <- match.arg(interval)
  method <- match.arg(method)
  check_positive(n, "n")
  check_prob(p1, "p1")
  check_prob(p2, "p2")
  check_number(corr, "corr")
  check_prob(conf_level, "conf_level")
  tail <- ci_tail(conf_level, interval)
  q <- stats::qnorm(1 - tail)
  cells <- paired_cells(p1, p2, corr)
  d <- p1 - p2
  if (method == "newcombe") {
    a <- one_prop_limits(n, p1, tail, "wilson")
    b <- one_prop_limits(n, p2, tail, "wilson")
    # correlation, reduced by the continuity correction when positive
    cov <- cells[["p11"]] * cells[["p00"]] - cells[["p10"]] * cells[["p01"]]
    if (cov > 0) cov <- max(0, cov - 1 / (2 * n))
    phi <- cov / sqrt(p1 * (1 - p1) * p2 * (1 - p2))
    low1 <- p1 - a[1]; upp1 <- a[2] - p1
    low2 <- p2 - b[1]; upp2 <- b[2] - p2
    lim <- c(d - sqrt(low1^2 - 2 * phi * low1 * upp2 + upp2^2),
             d + sqrt(upp1^2 - 2 * phi * upp1 * low2 + low2^2))
  } else {
    # Wald interval from the discordant counts, after the adjustment
    extra <- c(agresti_min = 0.5, bonett_price = 1, wald = 0,
               wald_cc = 0)[[method]]
    n_adj <- n + c(agresti_min = 2, bonett_price = 2, wald = 0,
                   wald_cc = 0)[[method]]
    b <- (n * cells[["p10"]] + extra) / n_adj
    cc <- (n * cells[["p01"]] + extra) / n_adj
    half <- q * sqrt((b + cc - (b - cc)^2) / n_adj)
    if (method == "wald_cc") half <- half + 1 / n
    lim <- (b - cc) + c(-1, 1) * half
  }
  ci_limits(d, lim[1], lim[2], interval, -1, 1)
}

#' Sample size for the confidence interval of the difference between two
#' paired proportions
#'
#' Smallest number of pairs whose expected confidence interval for
#' \code{p1 - p2} is no wider than \code{width}.
#'
#' @inheritParams ci_paired_proportions
#' @inheritParams ss_ci_one_mean
#'
#' @return A \code{\link{clinss_result}} object.
#'
#' @inherit ci_paired_proportions references
#'
#' @examples
#' ss_ci_paired_proportions(width = 0.10, p1 = 0.50, p2 = 0.41, corr = 0.51)
#'
#' @export
ss_ci_paired_proportions <- function(width, p1, p2, corr = 0,
                                     conf_level = 0.95,
                                     interval = c("two_sided", "lower",
                                                  "upper"),
                                     method = c("newcombe", "agresti_min",
                                                "bonett_price", "wald",
                                                "wald_cc"),
                                     dropout = 0) {
  interval <- match.arg(interval)
  method <- match.arg(method)
  check_ci_inputs(width, conf_level, dropout)
  ci_at <- function(n) ci_paired_proportions(n, p1, p2, corr, conf_level,
                                             interval, method)
  n <- smallest_n_ci(ci_at, width, interval)
  label <- c(newcombe = "Newcombe", agresti_min = "Agresti-Min",
             bonett_price = "Bonett-Price", wald = "Wald",
             wald_cc = "Wald, continuity correction")
  new_ci_result(
    n = c(pairs = n), ci = ci_at(n), width = width, conf_level = conf_level,
    interval = interval,
    target = "the difference between two paired proportions",
    method = sprintf(paste("Confidence Interval for the Difference Between",
                           "Two Paired Proportions (%s)"), label[[method]]),
    reference = REF_CI_PAIRED_PROPS,
    parameters = list(p1 = p1, p2 = p2, corr = corr, method = method),
    dropout = dropout)
}
