# ci-core.R
# Shared code for sample sizes based on the width of a confidence interval.
# Each procedure has a ci_*() function, which returns the interval expected
# for given sample sizes, and an ss_ci_*() function, which finds the smallest
# sample size whose expected interval is narrow enough.

# Quantile level left on each side: alpha/2 for two-sided intervals, alpha
# for one-sided limits.
#' @keywords internal
ci_tail <- function(conf_level, interval) {
  alpha <- 1 - conf_level
  if (interval == "two_sided") alpha / 2 else alpha
}

# Keep only the limit asked for; `lowest` and `highest` are the ends of the
# parameter range.
#' @keywords internal
ci_limits <- function(estimate, lower, upper, interval, lowest = -Inf,
                      highest = Inf) {
  if (interval == "lower") upper <- highest
  if (interval == "upper") lower <- lowest
  c(estimate = estimate, lower = max(lower, lowest),
    upper = min(upper, highest))
}

# Two-sided: upper minus lower limit. One-sided: distance from the estimate
# to the limit.
#' @keywords internal
ci_width <- function(ci, interval) {
  ci <- unname(ci)
  switch(interval, two_sided = ci[3] - ci[2], lower = ci[1] - ci[2],
         upper = ci[3] - ci[1])
}

#' @keywords internal
check_ci_inputs <- function(width, conf_level, dropout) {
  check_positive(width, "width")
  check_prob(conf_level, "conf_level")
  check_dropout(dropout)
}

# Proportions of exactly 0 or 1 are allowed for some intervals.
#' @keywords internal
check_proportion <- function(x, name) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x < 0 || x > 1) {
    stop(sprintf("`%s` must be between 0 and 1.", name), call. = FALSE)
  }
  invisible(x)
}

# Smallest n for which the interval returned by ci_at(n) is narrow enough.
#' @keywords internal
smallest_n_ci <- function(ci_at, width, interval, lower = 2L) {
  smallest_n(function(n) {
    w <- ci_width(ci_at(n), interval)
    is.finite(w) && w <= width * (1 + 1e-10)
  }, lower)
}

# Result object. `target` names the quantity being estimated.
#' @keywords internal
new_ci_result <- function(n, ci, width, conf_level, interval, target, method,
                          reference, parameters, dropout, events = NULL) {
  res <- new_clinss_result(
    n = n, n_total = as.integer(sum(n)), power_target = NULL,
    power_achieved = NULL, alpha = 1 - conf_level,
    sides = if (interval == "two_sided") 2L else 1L,
    hypothesis = "estimation", method = method, reference = reference,
    parameters = parameters, dropout = dropout,
    n_enrolled = if (dropout > 0) {
      as.integer(sum(adjust_dropout(n, dropout)))
    } else NULL,
    endpoint = "confidence_interval")
  res$conf_level <- conf_level
  res$interval <- interval
  res$width_target <- width
  res$width_achieved <- ci_width(ci, interval)
  res$ci <- ci
  res$target <- target
  res$events <- events
  res
}

#' @keywords internal
interval_label <- function(interval) {
  switch(interval, two_sided = "two-sided interval",
         lower = "one-sided, lower limit", upper = "one-sided, upper limit")
}

#' @keywords internal
report_confidence_interval <- function(x) {
  num <- function(v) format(signif(unname(v), 4))
  unit <- if (identical(names(x$n), "pairs")) "pairs" else "participants"
  conf <- paste0(format(100 * x$conf_level), "%")
  size <- sprintf("A total sample size of %d %s%s", x$n_total, unit,
                  if (length(x$n) > 1L) {
                    paste0(" (", describe_groups(x$n), ")")
                  } else "")
  precision <- if (x$interval == "two_sided") {
    sprintf(paste("is expected to give a two-sided %s confidence interval for",
                  "%s no wider than %s (expected interval %s to %s)"),
            conf, x$target, num(x$width_target), num(x$ci["lower"]),
            num(x$ci["upper"]))
  } else {
    sprintf(paste("is expected to give a one-sided %s %s confidence limit",
                  "for %s at a distance of at most %s from the estimate",
                  "(expected limit %s)"),
            conf, x$interval, x$target, num(x$width_target),
            num(x$ci[x$interval]))
  }
  estimate <- if (x$ci["estimate"] == 0 && x$target %in%
                  c("the mean", "the mean difference",
                    "the difference between two means")) {
    ""
  } else {
    sprintf(", assuming an estimate of %s", num(x$ci["estimate"]))
  }
  sprintf("%s %s%s. Method: %s.", size, precision, estimate, x$method)
}
