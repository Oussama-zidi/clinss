# mams-means.R
# Multi-arm multi-stage (MAMS) sample size for a continuous endpoint, comparing
# K treatment arms against a common control in a group-sequential search for the
# best treatment. The fixed-sample size is solved from the least favourable
# configuration (LFC) power of the simultaneous test with a Dunnett critical
# value; group-sequential futility and efficacy boundaries follow the sequential
# conditional probability ratio test (SCPRT).
#
# Reference: Wu J, Li Y, Zhu L (2023). Group sequential multi-arm multi-stage
# trial design with treatment selection. Statistics in Medicine 42:1480-1491.
#
# The K treatment-vs-control z-statistics share an exchangeable
# (equicorrelated) covariance with common correlation rho = r / (1 + r). Every
# K-dimensional multivariate normal probability in the paper therefore reduces
# to a one-dimensional integral over the shared latent factor, evaluated with
# stats::integrate(). This is fast and deterministic (no random numbers).

REF_MAMS_MEANS <- paste0(
  "Wu J, Li Y, Zhu L (2023). Group sequential multi-arm multi-stage trial ",
  "design with treatment selection. Statistics in Medicine 42:1480-1491. ",
  "doi:10.1002/sim.9682")

# Boundary coefficient a for a J-stage SCPRT with balanced (equally spaced)
# information times, at the recommended maximum conditional probability of
# discordance rho = 0.02 (Wu et al. 2023, Table 1).
.mams_a_balanced <- c(`2` = 2.109, `3` = 2.645, `4` = 2.953, `5` = 3.166,
                      `6` = 3.327, `7` = 3.456, `8` = 3.562, `9` = 3.652,
                      `10` = 3.729)

#' One-sided Dunnett critical value for equicorrelated comparisons
#'
#' Solves the family-wise error rate equation (Wu et al. 2023, Eq. 3) for the
#' critical value \eqn{c_\alpha} of \eqn{K} treatment-vs-control z-statistics
#' with common equicorrelation \eqn{\rho}:
#' \deqn{1 - \alpha = \int \phi(u)\,[\Phi((c + \sqrt{\rho}\,u)/\sqrt{1-\rho})]^K\,du.}
#'
#' @param k_arms Number of treatment arms \eqn{K} (each compared to control).
#' @param alpha One-sided family-wise error rate.
#' @param rho Common correlation \eqn{r/(1+r)} between the z-statistics.
#'
#' @return A single numeric value, \eqn{c_\alpha}.
#'
#' @references
#' Wu J, Li Y, Zhu L (2023). Group sequential multi-arm multi-stage trial
#' design with treatment selection. \emph{Statistics in Medicine}
#' 42:1480-1491. \doi{10.1002/sim.9682}
#'
#' @export
mams_critical_value <- function(k_arms, alpha, rho) {
  check_positive(k_arms, "k_arms")
  check_prob(alpha, "alpha")
  check_prob(rho, "rho")
  s <- sqrt(rho); s2 <- sqrt(1 - rho)
  below <- function(cc) stats::integrate(function(u)
      stats::dnorm(u) * stats::pnorm((cc + s * u) / s2)^k_arms,
      lower = -Inf, upper = Inf, rel.tol = 1e-11)$value
  stats::uniroot(function(cc) below(cc) - (1 - alpha),
                 interval = c(0, 12), tol = 1e-10)$root
}

#' SCPRT futility and efficacy boundaries for a MAMS design
#'
#' Group-sequential lower (futility) and upper (efficacy) boundaries for the
#' treatment-vs-control z-statistic at each equally spaced interim look, from
#' the sequential conditional probability ratio test (Wu et al. 2023,
#' Eq. 7 and 8):
#' \deqn{l_j = \frac{c_\alpha t_j - \sqrt{2 a t_j (1 - t_j)}}{\sqrt{t_j}},\quad
#'        u_j = \frac{c_\alpha t_j + \sqrt{2 a t_j (1 - t_j)}}{\sqrt{t_j}},}
#' with information time \eqn{t_j = j / J} and boundary coefficient \eqn{a} from
#' Table 1 (maximum conditional probability of discordance 0.02).
#'
#' @param stages Number of analyses \eqn{J} (interim looks plus the final look),
#'   an integer from 2 to 10.
#' @param c_alpha Final-analysis critical value from
#'   \code{\link{mams_critical_value}}.
#'
#' @return A data frame with one row per look: \code{look}, \code{info_time},
#'   \code{lower} (drop the arm below this), and \code{upper} (declare the arm
#'   effective above this).
#'
#' @references
#' Wu J, Li Y, Zhu L (2023). Group sequential multi-arm multi-stage trial
#' design with treatment selection. \emph{Statistics in Medicine}
#' 42:1480-1491. \doi{10.1002/sim.9682}
#'
#' @export
mams_boundaries <- function(stages, c_alpha) {
  J <- as.integer(stages)
  key <- as.character(J)
  if (!key %in% names(.mams_a_balanced)) {
    stop("`stages` must be an integer from 2 to 10 for balanced looks.",
         call. = FALSE)
  }
  a <- .mams_a_balanced[[key]]
  t <- seq_len(J) / J
  root <- sqrt(2 * a * t * (1 - t))
  data.frame(look = seq_len(J), info_time = t,
             lower = (c_alpha * t - root) / sqrt(t),
             upper = (c_alpha * t + root) / sqrt(t))
}

#' LFC power of a fixed-sample MAMS design
#'
#' Probability that the effective arm (standardised effect \code{delta1}) is
#' both selected (its z-statistic is the largest) and significant (exceeds
#' \eqn{c_\alpha}), when the remaining \eqn{K - 1} arms sit at the minimal
#' effect \code{delta0}. This is the least favourable configuration power
#' (Wu et al. 2023, Eq. 4, standardised form of Remark 2).
#'
#' @param n_control Control-arm sample size.
#' @param k_arms Number of treatment arms \eqn{K}.
#' @param delta1 Standardised clinically relevant effect \eqn{\delta^{(1)}} of
#'   the effective arm.
#' @param delta0 Standardised minimal (uninteresting) effect \eqn{\delta^{(0)}}
#'   of the remaining arms.
#' @param ratio Allocation ratio \eqn{r} of each treatment arm to control.
#' @param alpha One-sided family-wise error rate.
#' @param c_alpha Optional precomputed critical value; recomputed when
#'   \code{NULL}.
#' @param n_treat Optional exact per-treatment-arm size. Defaults to
#'   \code{ratio * n_control}. Supplying an integer computes the power at
#'   the exact allocation, with correlation
#'   \code{n_treat / (n_control + n_treat)} and effective information
#'   \code{1 / (1/n_control + 1/n_treat)}.
#'
#' @return The power as a single numeric value.
#'
#' @references
#' Wu J, Li Y, Zhu L (2023). Group sequential multi-arm multi-stage trial
#' design with treatment selection. \emph{Statistics in Medicine}
#' 42:1480-1491. \doi{10.1002/sim.9682}
#'
#' @export
power_mams_means <- function(n_control, k_arms, delta1, delta0 = 0,
                             ratio = 1, alpha = 0.05, c_alpha = NULL,
                             n_treat = NULL) {
  if (is.null(n_treat)) n_treat <- ratio * n_control
  rho <- n_treat / (n_control + n_treat)
  s <- sqrt(rho); s2 <- sqrt(1 - rho)
  if (is.null(c_alpha)) c_alpha <- mams_critical_value(k_arms, alpha, rho)
  scale <- sqrt(n_control * n_treat / (n_control + n_treat))
  th1 <- delta1 * scale; th0 <- delta0 * scale
  shift <- (th1 - th0) / s2
  stats::integrate(function(u) vapply(u, function(uu) {
    lo <- (c_alpha - th1 - s * uu) / s2
    stats::dnorm(uu) *
      stats::integrate(function(v)
        stats::dnorm(v) * stats::pnorm(v + shift)^(k_arms - 1),
        lower = lo, upper = Inf, rel.tol = 1e-9)$value
  }, numeric(1)), lower = -Inf, upper = Inf, rel.tol = 1e-9)$value
}

#' Sample size for a multi-arm multi-stage (MAMS) trial with a continuous endpoint
#'
#' Computes the sample size for a group-sequential trial comparing \code{k_arms}
#' treatment arms against a common control, selecting the best treatment. The
#' fixed-sample size is the smallest control-arm size whose least favourable
#' configuration power reaches the target, using a Dunnett critical value for
#' strong control of the one-sided family-wise error rate. When \code{stages}
#' exceeds 1, sequential conditional probability ratio test (SCPRT) futility and
#' efficacy boundaries are returned for equally spaced interim looks; the
#' maximum sample size is unchanged, since the SCPRT keeps the power close to
#' that of the fixed-sample design (Wu et al. 2023). In simulations of a design
#' with 90\% power, two or three analyses gave 89\%.
#'
#' Effects are specified on the standardised scale by default (no standard
#' deviation needed, per Remark 2 of the reference). Supply \code{sd} to give
#' \code{delta1} and \code{delta0} as raw mean differences from control instead.
#'
#' The search steps the control arm one participant at a time and evaluates
#' each candidate at its exact integer allocation, so it returns the smallest
#' patient-level design meeting the target power. Published designs that step
#' enrolment in whole allocation blocks (for example 2:1:1:1) can be one block
#' larger; any such design can be verified directly by calling
#' \code{\link{power_mams_means}} at its exact arm sizes via \code{n_treat}.
#'
#' @param delta1 Clinically relevant effect of the effective arm
#'   (\eqn{\delta^{(1)}}), standardised unless \code{sd} is given.
#' @param delta0 Minimal, uninteresting effect of the remaining arms
#'   (\eqn{\delta^{(0)}}), standardised unless \code{sd} is given. Defaults to 0.
#' @param k_arms Number of treatment arms \eqn{K} compared to the control.
#' @param power Target power (for example 0.80 or 0.90).
#' @param alpha One-sided family-wise error rate. Defaults to 0.05.
#' @param ratio Allocation ratio \eqn{r} of each treatment arm to control.
#' @param stages Number of analyses \eqn{J}: 1 for a fixed-sample design, or an
#'   integer from 2 to 10 for a group-sequential design with SCPRT boundaries.
#' @param sd Optional common standard deviation. When supplied, \code{delta1}
#'   and \code{delta0} are treated as raw mean differences from control and
#'   divided by \code{sd}.
#' @param dropout Anticipated dropout proportion in \eqn{[0, 1)}. Each arm is
#'   inflated to \code{ceiling(n / (1 - dropout))}; the total is reported as
#'   \code{n_enrolled} and the per-arm values in \code{parameters}.
#'
#' @return An object of class \code{"clinss_result"} (endpoint
#'   \code{"mams_means"}) with per-arm sample sizes \code{n} (control and per
#'   treatment arm), \code{n_total}, achieved and target power, the
#'   family-wise alpha, the method label, the design assumptions (including
#'   the critical value), and the reference. When \code{stages > 1},
#'   \code{tables$boundaries} holds the SCPRT boundary table.
#'
#' @references
#' Wu J, Li Y, Zhu L (2023). Group sequential multi-arm multi-stage trial
#' design with treatment selection. \emph{Statistics in Medicine}
#' 42:1480-1491. \doi{10.1002/sim.9682}
#'
#' @examples
#' # Five-arm (four treatments) fixed-sample design, TAILoR standardised effects
#' ss_mams_means(delta1 = 0.545, delta0 = 0.178, k_arms = 4,
#'               power = 0.90, alpha = 0.05)
#'
#' # Two-stage version with SCPRT boundaries
#' res <- ss_mams_means(delta1 = 0.545, delta0 = 0.178, k_arms = 3,
#'                      power = 0.90, alpha = 0.05, stages = 2)
#' res$tables$boundaries
#'
#' @export
ss_mams_means <- function(delta1, delta0 = 0, k_arms, power = 0.90,
                          alpha = 0.05, ratio = 1, stages = 1, sd = NULL,
                          dropout = 0) {
  check_number(delta1, "delta1")
  check_number(delta0, "delta0")
  check_positive(k_arms, "k_arms")
  check_prob(power, "power")
  check_prob(alpha, "alpha")
  check_positive(ratio, "ratio")
  if (k_arms < 2) {
    stop("`k_arms` must be at least 2; use ss_two_means() for a single ",
         "treatment versus control.", call. = FALSE)
  }
  k_arms <- as.integer(k_arms)
  stages <- as.integer(stages)
  if (stages < 1L) stop("`stages` must be a positive integer.", call. = FALSE)
  if (dropout < 0 || dropout >= 1) {
    stop("`dropout` must be in [0, 1).", call. = FALSE)
  }

  # standardise effects if a raw sd is supplied
  if (!is.null(sd)) {
    check_positive(sd, "sd")
    delta1 <- delta1 / sd
    delta0 <- delta0 / sd
  }
  eff <- delta1 - delta0
  if (eff <= 0) {
    stop("`delta1` must exceed `delta0` (the effective arm must be better ",
         "than the minimal effect).", call. = FALSE)
  }

  rho <- ratio / (1 + ratio)
  c_alpha <- mams_critical_value(k_arms, alpha, rho)

  # Smallest control-arm n reaching the target power, seeded from the
  # single-comparison approximation and searched upward. Every candidate is
  # evaluated at its exact integer allocation (n0, ceiling(ratio * n0)); when
  # the realized allocation departs from the nominal ratio, the correlation
  # and the Dunnett critical value are recomputed for that allocation.
  pw <- function(n) {
    nt <- ceiling(ratio * n)
    ca <- if (isTRUE(all.equal(nt, ratio * n))) c_alpha else NULL
    power_mams_means(n, k_arms, delta1, delta0, ratio, alpha,
                     c_alpha = ca, n_treat = nt)
  }
  seed <- ceiling((1 + ratio) / ratio *
                    ((c_alpha + stats::qnorm(power)) / delta1)^2)
  n0 <- max(2L, seed - 30L)
  repeat {
    if (pw(n0) >= power) break
    n0 <- n0 + 1L
    if (n0 > seed + 500L) {
      stop("Could not reach the target power below n = ", seed + 500L,
           "; check the inputs.", call. = FALSE)
    }
  }
  nt <- as.integer(ceiling(ratio * n0))
  c_alpha <- mams_critical_value(k_arms, alpha, nt / (n0 + nt))

  boundaries <- if (stages > 1L) mams_boundaries(stages, c_alpha) else NULL

  n_vec <- c(control = as.integer(n0), per_treatment = nt)
  n_total <- as.integer(n0 + k_arms * nt)

  n_enrolled <- NULL
  enrolled_control <- NULL
  enrolled_per_treatment <- NULL
  if (dropout > 0) {
    enrolled_control <- adjust_dropout(n0, dropout)
    enrolled_per_treatment <- adjust_dropout(nt, dropout)
    n_enrolled <- as.integer(enrolled_control +
                               k_arms * enrolled_per_treatment)
  }

  method <- if (stages > 1L) {
    sprintf(paste0("Group Sequential MAMS (SCPRT, %d stages) with Dunnett's ",
                   "correction"), stages)
  } else {
    "Fixed-Sample MAMS with Dunnett's correction"
  }

  res <- new_clinss_result(
    n = n_vec, n_total = n_total,
    power_target = power, power_achieved = pw(n0),
    alpha = alpha, sides = 1L, hypothesis = "superiority",
    method = method, reference = REF_MAMS_MEANS,
    parameters = list(k_arms = k_arms, delta1 = delta1, delta0 = delta0,
                      ratio = ratio, stages = stages, c_alpha = c_alpha,
                      sd = sd, enrolled_control = enrolled_control,
                      enrolled_per_treatment = enrolled_per_treatment),
    dropout = dropout, n_enrolled = n_enrolled, endpoint = "mams_means")
  if (!is.null(boundaries)) res$tables <- list(boundaries = boundaries)
  res
}
