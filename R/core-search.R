# core-search.R
# Shared search used by the survival and confidence interval procedures.

# Smallest integer n (from `lower` upward) for which ok(n) is TRUE.
# ok() must stay TRUE once it is TRUE, which holds for power that increases
# with n and for interval widths that decrease with n. The upper limit is
# doubled until ok() holds, then the interval is halved.
#' @keywords internal
smallest_n <- function(ok, lower = 2L) {
  if (ok(lower)) return(as.integer(lower))
  lo <- lower
  hi <- 2 * lower
  while (!ok(hi)) {
    lo <- hi
    hi <- 2 * hi
    if (hi > 1e9) {
      stop("No sample size below 1e9 reaches the target; check the inputs.",
           call. = FALSE)
    }
  }
  while (hi - lo > 1) {
    mid <- floor((lo + hi) / 2)
    if (ok(mid)) hi <- mid else lo <- mid
  }
  as.integer(hi)
}

#' @keywords internal
check_dropout <- function(dropout) {
  if (!is.numeric(dropout) || length(dropout) != 1L || is.na(dropout) ||
      dropout < 0 || dropout >= 1) {
    stop("`dropout` must be in [0, 1).", call. = FALSE)
  }
  invisible(dropout)
}

#' @keywords internal
check_sides <- function(sides) {
  if (!is.numeric(sides) || length(sides) != 1L || !(sides %in% c(1, 2))) {
    stop("`sides` must be 1 or 2.", call. = FALSE)
  }
  invisible(sides)
}
