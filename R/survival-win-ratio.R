# survival-win-ratio.R
# Win ratio for a composite endpoint with ranked components, with and
# without strata. Var(log(win ratio)) = sigma2 / N with
#   sigma2 = 4 (1 + p_tie) / (3 k (1 - k) (1 - p_tie)),
# k the proportion of participants in group 1 (Yu and Ganju 2022).

#' @keywords internal
REF_WIN_RATIO <- paste(
  "Yu, R.X., Ganju, J. (2022). Sample size formula for a win ratio endpoint.",
  "Statistics in Medicine, 41, 950-963.")

#' @keywords internal
REF_WIN_RATIO_STRATA <- paste(
  "Yu, R.X., Ganju, J. (2022). Sample size formula for a win ratio endpoint.",
  "Statistics in Medicine, 41, 950-963;",
  "Dong, G., Qiu, J., Wang, D., Vandemeulebroecke, M. (2018). The stratified",
  "win ratio. Journal of Biopharmaceutical Statistics, 28, 778-796.")

#' Power for a win ratio
#'
#' Every participant of group 1 (treatment) is compared with every
#' participant of group 2 (control), within strata when there are several.
#' The win ratio is the number of comparisons won by group 1 over the number
#' lost. For a stratified design give one value per stratum for \code{n1},
#' \code{n2}, \code{win_ratio} and \code{weights}.
#'
#' @param n1 Sample size in group 1 (treatment), one value per stratum.
#' @param n2 Sample size in group 2 (control). Defaults to \code{n1}.
#' @param win_ratio Expected win ratio, one value per stratum.
#' @param p_tie Proportion of comparisons that end in a tie.
#' @param weights Stratum weights. Equal by default.
#' @param alpha Significance level.
#' @param sides 1 or 2.
#'
#' @details
#' With strata, the win ratio is
#' \eqn{\sum w_h N_h P_{W,h} / \sum w_h N_h P_{L,h}}, and the variance of its
#' logarithm is \eqn{\sigma^2 \sum w_h^2 N_h / (\sum w_h N_h)^2}. The
#' allocation ratio and the proportion of ties are assumed to be the same in
#' all strata.
#'
#' @return The power as a single numeric value.
#'
#' @references
#' Yu, R.X., Ganju, J. (2022). Sample size formula for a win ratio endpoint.
#' \emph{Statistics in Medicine}, 41, 950--963.
#'
#' Dong, G., Qiu, J., Wang, D., Vandemeulebroecke, M. (2018). The stratified
#' win ratio. \emph{Journal of Biopharmaceutical Statistics}, 28, 778--796.
#'
#' Pocock, S.J., Ariti, C.A., Collier, T.J., Wang, D. (2012). The win ratio: a
#' new approach to the analysis of composite endpoints in clinical trials
#' based on clinical priorities. \emph{European Heart Journal}, 33, 176--182.
#'
#' @examples
#' power_win_ratio(n1 = 250, win_ratio = 1.43, p_tie = 0.16)
#'
#' @export
power_win_ratio <- function(n1, n2 = n1, win_ratio, p_tie = 0,
                            weights = rep(1, length(win_ratio)),
                            alpha = 0.05, sides = 2) {
  check_win_ratio(win_ratio, p_tie, weights)
  check_prob(alpha, "alpha")
  check_sides(sides)
  if (length(n1) != length(win_ratio) || length(n2) != length(win_ratio)) {
    stop("`n1`, `n2` and `win_ratio` must have one value per stratum.",
         call. = FALSE)
  }
  n <- n1 + n2
  k <- sum(n1) / sum(n)
  sigma2 <- 4 * (1 + p_tie) / (3 * k * (1 - k) * (1 - p_tie))
  wr <- combined_win_ratio(win_ratio, p_tie, weights * n)
  se <- sqrt(sigma2 * sum(weights^2 * n)) / sum(weights * n)
  stats::pnorm(abs(log(wr)) / se - z_alpha(alpha, sides))
}

#' @keywords internal
check_win_ratio <- function(win_ratio, p_tie, weights) {
  if (!is.numeric(win_ratio) || anyNA(win_ratio) || any(win_ratio <= 0)) {
    stop("`win_ratio` must be positive.", call. = FALSE)
  }
  check_loss(p_tie, "p_tie")
  if (length(weights) != length(win_ratio) || any(weights <= 0)) {
    stop("`weights` must have one positive value per stratum.",
         call. = FALSE)
  }
}

#' @keywords internal
combined_win_ratio <- function(win_ratio, p_tie, weights) {
  p_loss <- (1 - p_tie) / (1 + win_ratio)
  p_win <- win_ratio * p_loss
  sum(weights * p_win) / sum(weights * p_loss)
}

#' Sample size for a win ratio
#'
#' Smallest sample size for comparing two groups with a win ratio, with or
#' without strata.
#'
#' @inheritParams power_win_ratio
#' @param strata Proportion of participants in each stratum. Equal by
#'   default.
#' @param power Target power.
#' @param ratio Allocation ratio \eqn{n_2 / n_1}.
#' @param dropout Proportion of participants who will not be evaluable, used
#'   to inflate the enrolled size.
#'
#' @return A \code{\link{clinss_result}} object. With several strata,
#'   \code{tables$strata} gives the sample size per stratum.
#'
#' @inherit power_win_ratio details references
#'
#' @examples
#' ss_win_ratio(win_ratio = 1.4, p_tie = 0.1)
#'
#' # Three strata of equal size
#' ss_win_ratio(win_ratio = c(1.5, 1.6, 1.5), p_tie = 0.3)
#'
#' @export
ss_win_ratio <- function(win_ratio, p_tie = 0,
                         strata = rep(1, length(win_ratio)) /
                           length(win_ratio),
                         weights = rep(1, length(win_ratio)),
                         power = 0.90, alpha = 0.05, sides = 2, ratio = 1,
                         dropout = 0) {
  check_win_ratio(win_ratio, p_tie, weights)
  check_prob(power, "power")
  check_positive(ratio, "ratio")
  check_dropout(dropout)
  if (length(strata) != length(win_ratio) || any(strata <= 0)) {
    stop("`strata` must have one positive value per stratum.", call. = FALSE)
  }
  strata <- strata / sum(strata)
  wr <- combined_win_ratio(win_ratio, p_tie, weights * strata)
  if (abs(log(wr)) < 1e-8) {
    stop("The win ratio must differ from 1.", call. = FALSE)
  }
  # group sizes per stratum when group 1 has n participants in total
  size1 <- function(n) ceiling(n * strata - 1e-9)
  size2 <- function(n) ceiling(ratio * size1(n) - 1e-9)
  pw_at <- function(n) {
    power_win_ratio(size1(n), size2(n), win_ratio, p_tie, weights, alpha,
                    sides)
  }
  n <- smallest_n(function(n) pw_at(n) >= power)
  n1 <- as.integer(size1(n))
  n2 <- as.integer(size2(n))
  wr <- combined_win_ratio(win_ratio, p_tie, weights * (n1 + n2))
  res <- new_survival_result(
    n = c(`group 1` = sum(n1), `group 2` = sum(n2)), events = NULL,
    aim = sprintf(paste("to detect a win ratio of %s, assuming that %s%% of",
                        "comparisons are ties"),
                  format(wr, digits = 4), format(100 * p_tie)),
    power_target = power, power_achieved = pw_at(n), alpha = alpha,
    sides = sides, hypothesis = "superiority",
    method = if (length(win_ratio) > 1) {
      "Stratified Win Ratio Test"
    } else {
      "Win Ratio Test"
    },
    reference = if (length(win_ratio) > 1) {
      REF_WIN_RATIO_STRATA
    } else {
      REF_WIN_RATIO
    },
    parameters = list(win_ratio = win_ratio, combined_win_ratio = wr,
                      p_tie = p_tie, weights = weights, ratio = ratio),
    dropout = dropout)
  if (length(win_ratio) > 1) {
    res$tables <- list(strata = data.frame(
      stratum = seq_along(win_ratio), win_ratio = win_ratio,
      weight = weights, n1 = n1, n2 = n2))
  }
  res
}
