# tests/tests.R
# Run automatically by R CMD check. Any error (stopifnot failure) fails the
# check. Structure: one block per procedure, each validated against
# (a) an independent implementation in base R (stats::power.t.test),
# (b) closed-form values computed from the published formulas, and
# (c) internal consistency: power(n) >= target and power(n - 1) < target.

library(clinss)

tol <- 1e-8

# ---------------------------------------------------------------------------
# 1. Two means, superiority, t-test: cross-validate against power.t.test
#    Julious (2004): standardized effect 0.5, 90% power, two-sided 0.05
#    gives 86 per group for the t-test.
# ---------------------------------------------------------------------------
res <- ss_two_means(effect = 5, sd = 10, power = 0.90, alpha = 0.05,
                    hypothesis = "superiority", sides = 2, test = "t")
stopifnot(res$n[["group 1"]] == 86L, res$n[["group 2"]] == 86L,
          res$n_total == 172L)

ref <- stats::power.t.test(n = 86, delta = 5, sd = 10, sig.level = 0.05,
                           type = "two.sample", alternative = "two.sided", strict = TRUE)
stopifnot(abs(res$power_achieved - ref$power) < 1e-6)

# smallest n property
p_at <- function(n) power_two_means(n, n, effect = 5, sd = 10, alpha = 0.05,
                                    hypothesis = "superiority", sides = 2,
                                    test = "t")
stopifnot(p_at(86) >= 0.90, p_at(85) < 0.90)

# power engine agrees with power.t.test across a grid of n
for (n in c(10, 25, 50, 100, 400)) {
  ours   <- power_two_means(n, n, effect = 3, sd = 8, alpha = 0.05,
                            hypothesis = "superiority", sides = 2, test = "t")
  theirs <- stats::power.t.test(n = n, delta = 3, sd = 8,
                                sig.level = 0.05, strict = TRUE)$power
  stopifnot(abs(ours - theirs) < 1e-6)
}

# ---------------------------------------------------------------------------
# 2. Two means, superiority, z-test: closed form
#    n1 = (1 + 1/r) sigma^2 (z_{1-a/2} + z_{1-b})^2 / delta^2
#    Chow, Shao & Wang (2008) eq. 3.2.3 form; Julious (2004) eq. (5).
# ---------------------------------------------------------------------------
res_z <- ss_two_means(effect = 5, sd = 10, power = 0.90, alpha = 0.05,
                      sides = 2, test = "z")
n_closed <- 2 * (10 / 5)^2 * (qnorm(0.975) + qnorm(0.90))^2
stopifnot(res_z$n[["group 1"]] == ceiling(n_closed))   # 85

# ---------------------------------------------------------------------------
# 3. Unequal allocation: ratio = 2 (n2 = 2 n1)
#    n1 = (1 + 1/2) sigma^2 (za + zb)^2 / delta^2
# ---------------------------------------------------------------------------
res_r <- ss_two_means(effect = 5, sd = 10, power = 0.90, alpha = 0.05,
                      sides = 2, test = "z", ratio = 2)
n1_closed <- (1 + 1 / 2) * (10 / 5)^2 * (qnorm(0.975) + qnorm(0.90))^2
stopifnot(res_r$n[["group 1"]] == ceiling(n1_closed),
          res_r$n[["group 2"]] == 2 * res_r$n[["group 1"]])

# ---------------------------------------------------------------------------
# 4. Noninferiority, z-test: closed form with shifted effect
#    Julious (2004), Section 4: n1 = (1+1/r) sigma^2 (za+zb)^2/(d+m)^2, 1-sided
# ---------------------------------------------------------------------------
res_ni <- ss_two_means(effect = 0, sd = 20, margin = 10, alpha = 0.025,
                       power = 0.90, hypothesis = "noninferiority", test = "z")
n_ni <- 2 * (20 / 10)^2 * (qnorm(0.975) + qnorm(0.90))^2
stopifnot(res_ni$n[["group 1"]] == ceiling(n_ni), res_ni$sides == 1L)

# t-test version: internal consistency and dominance over z
res_ni_t <- ss_two_means(effect = 0, sd = 20, margin = 10, alpha = 0.025,
                         power = 0.90, hypothesis = "noninferiority",
                         test = "t")
stopifnot(res_ni_t$n[["group 1"]] >= res_ni$n[["group 1"]])
p_ni <- function(n) power_two_means(n, n, effect = 0, sd = 20, alpha = 0.025,
                                    hypothesis = "noninferiority",
                                    margin = 10, test = "t")
stopifnot(p_ni(res_ni_t$n[["group 1"]]) >= 0.90,
          p_ni(res_ni_t$n[["group 1"]] - 1L) < 0.90)

# ---------------------------------------------------------------------------
# 5. Superiority by a margin equals superiority with effect - margin (z-test)
# ---------------------------------------------------------------------------
a <- ss_two_means(effect = 8, sd = 10, margin = 3, alpha = 0.025,
                  power = 0.80, hypothesis = "superiority_margin", test = "z")
b <- ss_two_means(effect = 5, sd = 10, alpha = 0.025, power = 0.80,
                  sides = 1, hypothesis = "superiority", test = "z")
stopifnot(a$n_total == b$n_total)

# ---------------------------------------------------------------------------
# 6. Equivalence (TOST)
#    Zero true difference, z-test closed form (Julious 2004, Section 6):
#    n1 = (1+1/r) sigma^2 (z_{1-a} + z_{1-b/2})^2 / m^2
# ---------------------------------------------------------------------------
res_eq <- ss_two_means(effect = 0, sd = 10, margin = 5, alpha = 0.05,
                       power = 0.80, hypothesis = "equivalence", test = "z")
n_eq <- 2 * (10 / 5)^2 * (qnorm(0.95) + qnorm(0.90))^2
stopifnot(res_eq$n[["group 1"]] == ceiling(n_eq))

# TOST power is symmetric in the sign of the true effect
p1 <- power_two_means(60, 60, effect =  1, sd = 10, alpha = 0.05,
                      hypothesis = "equivalence", margin = 5, test = "t")
p2 <- power_two_means(60, 60, effect = -1, sd = 10, alpha = 0.05,
                      hypothesis = "equivalence", margin = 5, test = "t")
stopifnot(abs(p1 - p2) < tol)

# TOST power at the margin boundary is at most alpha
pb <- power_two_means(200, 200, effect = 5, sd = 10, alpha = 0.05,
                      hypothesis = "equivalence", margin = 5, test = "z")
stopifnot(pb <= 0.05 + 1e-9)

# ---------------------------------------------------------------------------
# 7. One mean and paired means: cross-validate against power.t.test
# ---------------------------------------------------------------------------
res1 <- ss_one_mean(effect = 5, sd = 10, power = 0.90, alpha = 0.05, sides = 2)
ref1 <- stats::power.t.test(delta = 5, sd = 10, sig.level = 0.05,
                            power = 0.90, type = "one.sample")
stopifnot(res1$n[["subjects"]] == ceiling(ref1$n))

resp <- ss_paired_means(effect = 2, sd_diff = 6, power = 0.80, alpha = 0.05,
                        sides = 2)
refp <- stats::power.t.test(delta = 2, sd = 6, sig.level = 0.05,
                            power = 0.80, type = "paired")
stopifnot(resp$n[["pairs"]] == ceiling(refp$n))

# ---------------------------------------------------------------------------
# 8. Dropout inflation: n_enrolled = ceiling(n_total / (1 - dropout))
# ---------------------------------------------------------------------------
res_d <- ss_two_means(effect = 5, sd = 10, power = 0.90, alpha = 0.05,
                      sides = 2, dropout = 0.15)
stopifnot(res_d$n_enrolled == ceiling(res_d$n_total / 0.85))

# ---------------------------------------------------------------------------
# 9. Result object and methods
# ---------------------------------------------------------------------------
stopifnot(inherits(res, "clinss_result"))
out <- capture.output(print(res))
stopifnot(length(out) > 3)
df <- as.data.frame(res)
stopifnot(is.data.frame(df), df$n_total == 172L)
txt <- report(res)
stopifnot(is.character(txt), grepl("172", txt), grepl("90%", txt))
txt_d <- report(res_d)
stopifnot(grepl("dropout", txt_d))

# ---------------------------------------------------------------------------
# 10. Input validation errors
# ---------------------------------------------------------------------------
expect_error <- function(expr) {
  ok <- tryCatch({ expr; FALSE }, error = function(e) TRUE)
  stopifnot(ok)
}
expect_error(ss_two_means(effect = 0, sd = 10))                    # zero effect
expect_error(ss_two_means(effect = 5, sd = -1))                    # bad sd
expect_error(ss_two_means(effect = 5, sd = 10, power = 1.2))       # bad power
expect_error(ss_two_means(effect = -3, sd = 10, margin = 2,
                          hypothesis = "noninferiority"))          # wrong side
expect_error(ss_two_means(effect = 6, sd = 10, margin = 5,
                          hypothesis = "equivalence"))             # |eff|>=m


# ===========================================================================
# v0.2.0: Binary endpoints
# ===========================================================================

# ---------------------------------------------------------------------------
# 11. Two proportions, superiority: cross-validate against power.prop.test
#     (base R independent implementation; same pooled-variance formula)
# ---------------------------------------------------------------------------
for (cfg in list(c(0.60, 0.40, 50), c(0.65, 0.45, 80), c(0.30, 0.15, 120))) {
  p1 <- cfg[1]; p2 <- cfg[2]; n <- cfg[3]
  ours   <- power_two_proportions(n1 = n, p1 = p1, p2 = p2, alpha = 0.05,
                                  hypothesis = "superiority", sides = 2)
  theirs <- stats::power.prop.test(n = n, p1 = p1, p2 = p2,
                                   sig.level = 0.05, strict = TRUE)$power
  # strict = TRUE makes power.prop.test include the wrong-tail rejection
  # probability, matching our exact two-sided power.
  stopifnot(abs(ours - theirs) < 1e-6)
}

res_2p <- ss_two_proportions(p1 = 0.60, p2 = 0.40, power = 0.90,
                             alpha = 0.05, sides = 2)
refn <- stats::power.prop.test(p1 = 0.60, p2 = 0.40, power = 0.90,
                               sig.level = 0.05, strict = TRUE)$n
stopifnot(res_2p$n[["group 1"]] == ceiling(refn))

# ---------------------------------------------------------------------------
# 12. Farrington-Manning restricted MLE: closed-form cubic vs independent
#     numerical maximization of the restricted binomial likelihood
# ---------------------------------------------------------------------------
fm_mle_num <- function(p1, p2, n1, n2, d0) {
  negll <- function(p2t) {
    p1t <- p2t + d0
    -(n1 * (p1 * log(p1t) + (1 - p1) * log(1 - p1t)) +
      n2 * (p2 * log(p2t) + (1 - p2) * log(1 - p2t)))
  }
  lo <- max(1e-10, -d0 + 1e-10); hi <- min(1 - 1e-10, 1 - d0 - 1e-10)
  opt <- stats::optimize(negll, c(lo, hi), tol = 1e-12)
  c(p1t = opt$minimum + d0, p2t = opt$minimum)
}

fm_cf <- clinss:::fm_restricted_mle
set.seed(1)
for (i in 1:50) {
  p1 <- runif(1, 0.10, 0.90); p2 <- runif(1, 0.10, 0.90)
  n1 <- sample(20:400, 1);    n2 <- sample(20:400, 1)
  d0 <- runif(1, max(-0.3, -p2 + 0.05), min(0.3, 1 - p2 - 0.05, p1 - 0.05))
  a <- fm_cf(p1, p2, n1, n2, d0)
  b <- fm_mle_num(p1, p2, n1, n2, d0)
  stopifnot(max(abs(a - b)) < 1e-6)
  stopifnot(abs(a["p1t"] - a["p2t"] - d0) < 1e-10)
  stopifnot(all(a > 0), all(a < 1))
}

# d0 = 0 must reduce to the pooled proportion
a0 <- fm_cf(0.6, 0.4, 100, 200, 0)
stopifnot(abs(a0[["p1t"]] - (100 * 0.6 + 200 * 0.4) / 300) < 1e-12)

# ---------------------------------------------------------------------------
# 13. Two proportions, non-inferiority (Farrington-Manning)
# ---------------------------------------------------------------------------
res_ni2 <- ss_two_proportions(p1 = 0.85, p2 = 0.85, margin = 0.10,
                              alpha = 0.025, power = 0.90,
                              hypothesis = "noninferiority")
stopifnot(res_ni2$sides == 1L)
p_at <- function(n) power_two_proportions(n, n, p1 = 0.85, p2 = 0.85,
                                          margin = 0.10, alpha = 0.025,
                                          hypothesis = "noninferiority")
stopifnot(p_at(res_ni2$n[["group 1"]]) >= 0.90,
          p_at(res_ni2$n[["group 1"]] - 1L) < 0.90)

# ---------------------------------------------------------------------------
# 14. Two proportions, equivalence: symmetry and boundary behaviour
# ---------------------------------------------------------------------------
pe1 <- power_two_proportions(300, 300, p1 = 0.72, p2 = 0.70, margin = 0.10,
                             alpha = 0.05, hypothesis = "equivalence")
pe2 <- power_two_proportions(300, 300, p1 = 0.70, p2 = 0.72, margin = 0.10,
                             alpha = 0.05, hypothesis = "equivalence")
stopifnot(abs(pe1 - pe2) < 1e-9)

pb2 <- power_two_proportions(2000, 2000, p1 = 0.80, p2 = 0.70, margin = 0.10,
                             alpha = 0.05, hypothesis = "equivalence")
stopifnot(pb2 <= 0.05 + 1e-9)

# ---------------------------------------------------------------------------
# 15. One proportion, exact test: rejection threshold agrees with binom.test
# ---------------------------------------------------------------------------
res_1p <- ss_one_proportion(p = 0.35, p0 = 0.20, power = 0.80, alpha = 0.05,
                            sides = 1)
n <- res_1p$n[["subjects"]]
k <- clinss:::exact_crit_upper(n, 0.20, 0.05)
# k must reject (p-value <= alpha) while k - 1 must not
stopifnot(stats::binom.test(k, n, 0.20,
                            alternative = "greater")$p.value <= 0.05)
stopifnot(stats::binom.test(k - 1, n, 0.20,
                            alternative = "greater")$p.value > 0.05)
# achieved power matches direct binomial tail computation
stopifnot(abs(res_1p$power_achieved -
              stats::pbinom(k - 1, n, 0.35, lower.tail = FALSE)) < 1e-12)
# first-n property: no smaller n reaches the target
for (m in 2:(n - 1)) {
  stopifnot(power_one_proportion(m, p = 0.35, p0 = 0.20, alpha = 0.05,
                                 hypothesis = "superiority", sides = 1) < 0.80)
}

# ---------------------------------------------------------------------------
# 16. One proportion, z-test: closed-form check
#     n from  ( z_a * sqrt(p0 q0) + z_b * sqrt(p q) )^2 / (p - p0)^2
# ---------------------------------------------------------------------------
res_1z <- ss_one_proportion(p = 0.35, p0 = 0.20, power = 0.80, alpha = 0.05,
                            sides = 1, test = "z")
n_cf <- (qnorm(0.95) * sqrt(0.20 * 0.80) +
         qnorm(0.80) * sqrt(0.35 * 0.65))^2 / 0.15^2
stopifnot(res_1z$n[["subjects"]] == ceiling(n_cf))

# ---------------------------------------------------------------------------
# 17. Binary results: object integrity and report wording
# ---------------------------------------------------------------------------
stopifnot(res_2p$endpoint == "two_proportions",
          res_1p$endpoint == "one_proportion")
txt2 <- report(res_ni2)
stopifnot(grepl("non-inferiority", txt2), grepl("percentage points", txt2),
          grepl("85.0%", txt2))
txt1 <- report(res_1p)
stopifnot(grepl("reference value", txt1), grepl("35.0%", txt1))
df2 <- as.data.frame(res_2p)
stopifnot(df2$n_total == res_2p$n_total)

# ---------------------------------------------------------------------------
# 18. Binary input validation
# ---------------------------------------------------------------------------
expect_error(ss_two_proportions(p1 = 0.5, p2 = 0.5))              # no diff
expect_error(ss_two_proportions(p1 = 1.2, p2 = 0.5))              # bad p
expect_error(ss_two_proportions(p1 = 0.60, p2 = 0.80, margin = 0.10,
                                hypothesis = "noninferiority"))   # wrong side
expect_error(ss_one_proportion(p = 0.50, p0 = 0.10, margin = 0.20,
                               hypothesis = "noninferiority"))    # p0-m < 0
expect_error(power_one_proportion(50, p = 0.5, p0 = 0.95, margin = 0.10,
                                  hypothesis = "superiority_margin"))

# ===========================================================================
# MAMS, continuous endpoint (v0.3.0). Wu, Li and Zhu (2023), Statistics in
# Medicine 42:1480-1491.
# ===========================================================================

# ---------------------------------------------------------------------------
# 19. Dunnett critical values (paper: K=2 1.916, K=3 2.062, K=4 2.161) and the
#     K = 1 reduction to the unadjusted z quantile (Dunnett 1955)
# ---------------------------------------------------------------------------
stopifnot(
  abs(mams_critical_value(2, 0.05, 0.5) - 1.916) < 5e-4,
  abs(mams_critical_value(3, 0.05, 0.5) - 2.062) < 5e-4,
  abs(mams_critical_value(4, 0.05, 0.5) - 2.161) < 1e-3,
  abs(mams_critical_value(1, 0.05, 0.5) - qnorm(0.95)) < 1e-6)

# ---------------------------------------------------------------------------
# 20. Fixed-sample per-arm size (paper: K=3 79 per arm, K=4 84 per arm) and
#     all 24 rows of Wu et al. Table 4 (maximum total N)
# ---------------------------------------------------------------------------
stopifnot(
  ss_mams_means(0.545, 0.178, 3, 0.90, 0.05)$n[["control"]] == 79,
  ss_mams_means(0.545, 0.178, 4, 0.90, 0.05)$n[["control"]] == 84)
tab4 <- matrix(c(
  2,0,0.5,246, 2,0,0.545,207, 2,0,0.6,171, 2,0,0.7,126,
  2,0.178,0.5,255, 2,0.178,0.545,213, 2,0.178,0.6,177, 2,0.178,0.7,129,
  3,0,0.5,360, 3,0,0.545,304, 3,0,0.6,252, 3,0,0.7,184,
  3,0.178,0.5,380, 3,0.178,0.545,316, 3,0.178,0.6,256, 3,0.178,0.7,188,
  4,0,0.5,475, 4,0,0.545,400, 4,0,0.6,330, 4,0,0.7,245,
  4,0.178,0.5,505, 4,0.178,0.545,420, 4,0.178,0.6,340, 4,0.178,0.7,250),
  ncol = 4, byrow = TRUE)
for (i in seq_len(nrow(tab4))) {
  stopifnot(ss_mams_means(tab4[i, 3], tab4[i, 2], tab4[i, 1], 0.90,
                          0.05)$n_total == tab4[i, 4])
}

# ---------------------------------------------------------------------------
# 21. SCPRT boundaries: Table 2 (K=4, J=3), TAILoR redesign (Section 6), and
#     the J = 2 closed form a = qnorm(0.98)^2 / 2 (Xiong 1995)
# ---------------------------------------------------------------------------
b <- mams_boundaries(3, mams_critical_value(4, 0.05, 0.5))
stopifnot(
  max(abs(b$lower - c(-0.630, 0.437, 2.161))) < 2e-3,
  max(abs(b$upper - c( 3.126, 3.092, 2.161))) < 2e-3)
bt <- mams_boundaries(2, mams_critical_value(3, 0.05, 0.5))
stopifnot(abs(bt$lower[1] - 0.006) < 2e-3, abs(bt$upper[1] - 2.911) < 2e-3)
stopifnot(abs(qnorm(0.98)^2 / 2 - 2.109) < 5e-4)

# ---------------------------------------------------------------------------
# 22. Smallest n property, object integrity, report, data frame, sd interface
# ---------------------------------------------------------------------------
res <- ss_mams_means(0.545, 0.178, 3, 0.90, 0.05)
n0 <- res$n[["control"]]
stopifnot(power_mams_means(n0,     3, 0.545, 0.178) >= 0.90,
          power_mams_means(n0 - 1, 3, 0.545, 0.178) <  0.90)
stopifnot(res$endpoint == "mams_means", res$sides == 1L)
txt <- report(res)
stopifnot(grepl("Dunnett", txt), grepl("least favourable configuration", txt))
stopifnot(as.data.frame(res)$n_control == 79)
bb <- ss_mams_means(0.545 * 3.8, 0.178 * 3.8, 3, 0.90, 0.05, sd = 3.8)
stopifnot(bb$n_total == res$n_total)
rs <- ss_mams_means(0.545, 0.178, 3, 0.90, 0.05, stages = 2, dropout = 0.10)
stopifnot(nrow(rs$tables$boundaries) == 2,
          rs$n_enrolled == 4 * ceiling(79 / 0.9))

# ---------------------------------------------------------------------------
# 23. Unequal allocation (2:1:1:1, alpha 0.025, K = 3): six published powers
#     of a worked example, evaluated at the exact integer allocations
# ---------------------------------------------------------------------------
d0 <- 0.5 / 3.8
ex1 <- rbind(c(116, 2.0/3.8, 0.80754), c( 86, 2.3/3.8, 0.80098),
             c(148, 2.0/3.8, 0.90125), c(112, 2.3/3.8, 0.90333),
             c(180, 2.0/3.8, 0.95191), c(134, 2.3/3.8, 0.95008))
for (i in seq_len(nrow(ex1))) {
  p <- power_mams_means(ex1[i, 1], 3, ex1[i, 2], d0, ratio = 0.5,
                        alpha = 0.025, n_treat = ex1[i, 1] / 2)
  stopifnot(abs(p - ex1[i, 3]) < 5e-4)
}
res <- ss_mams_means(delta1 = 2.0, delta0 = 0.5, k_arms = 3, sd = 3.8,
                     power = 0.80, alpha = 0.025, ratio = 0.5)
n0 <- res$n[["control"]]; nt <- res$n[["per_treatment"]]
stopifnot(abs(res$power_achieved -
  power_mams_means(n0, 3, 2/3.8, d0, 0.5, 0.025, n_treat = nt)) < 1e-10)

# ---------------------------------------------------------------------------
# 24. Continuous MAMS input validation
# ---------------------------------------------------------------------------
expect_error(ss_mams_means(0.5, 0.5, 3))                 # delta1 not > delta0
expect_error(ss_mams_means(0.5, 0.1, 1))                 # k_arms < 2
expect_error(ss_mams_means(0.5, 0.1, 3, stages = 11))    # stages out of table
expect_error(ss_mams_means(0.5, 0.1, 3, dropout = 1))    # bad dropout

# ===========================================================================
# MAMS, time-to-event outcome (v0.3.0). Royston et al. (2011) Trials 12:81;
# Bratton et al. (2015) Stata Journal 15:350; Blenkinsop and
# Choodari-Oskooei (2019) Stata Journal 19:782.
# ===========================================================================

stamp <- function(arms, method = "classic", ...) {
  ss_mams_survival(arms = arms, accrual = 500,
                   alpha = c(0.5, 0.25, 0.1, 0.025),
                   power = c(0.95, 0.95, 0.95, 0.9), hr1 = 0.75,
                   surv_time = c(2, 4), ratio = 0.5, method = method, ...)
}

# ---------------------------------------------------------------------------
# 25. Bratton et al. (2015), STAMPEDE design arms (6, 5, 3, 2): every
#     published number of the design output, and the pairwise rates
# ---------------------------------------------------------------------------
res <- stamp(c(6, 5, 3, 2), fwer = FALSE)
st <- res$tables$stages
stopifnot(
  identical(as.numeric(st$events_control), c(113, 216, 334, 405)),
  identical(as.numeric(st$events_total),   c(343, 572, 612, 568)),
  identical(as.numeric(st$n_total),        c(1218, 1757, 2216, 3014)),
  identical(as.numeric(st$n_control),      c(348, 528, 757, 1289)),
  max(abs(st$crit_hr - c(1.000, 0.924, 0.886, 0.845))) < 5e-4,
  max(abs(st$length  - c(2.436, 1.078, 0.919, 1.594))) < 5e-4,
  max(abs(st$time    - c(2.436, 3.514, 4.433, 6.027))) < 5e-4,
  max(abs(st$power   - c(0.950, 0.951, 0.950, 0.900))) < 5e-4,
  abs(res$operating$pw_alpha - 0.0118) < 5e-4,
  abs(res$operating$pw_power - 0.833) < 5e-4)

# Probabilities of k arms passing each stage (published, simulated)
res <- stamp(c(6, 5, 3, 2), n_sim = 1e5, seed = 2015)
pub <- rbind(c(0.114, 0.178, 0.208, 0.208, 0.178, 0.114),
             c(0.411, 0.279, 0.167, 0.089, 0.041, 0.013),
             c(0.719, 0.194, 0.061, 0.020, 0.005, 0.001),
             c(0.948, 0.046, 0.005, 0.001, 0.000, 0.000))
stopifnot(max(abs(as.matrix(res$tables$arms_passing) - pub)) < 0.007,
          abs(res$operating$fwer - 0.1030) < 0.004)    # maximum FWER

# ---------------------------------------------------------------------------
# 26. Blenkinsop and Choodari-Oskooei (2019), arms (6, 6, 6, 6): design part
#     and Haybittle-Peto efficacy critical HR as printed (anchored on HR1)
# ---------------------------------------------------------------------------
res <- stamp(c(6, 6, 6, 6), fwer = FALSE)
st <- res$tables$stages
stopifnot(
  identical(as.numeric(st$events_control), c(113, 216, 334, 403)),
  identical(as.numeric(st$events_total),   c(343, 661, 1034, 1228)),
  identical(as.numeric(st$n_total),        c(1218, 1778, 2324, 3412)),
  identical(as.numeric(st$n_control),      c(348, 508, 664, 975)),
  max(abs(st$crit_hr - c(1.000, 0.924, 0.886, 0.844))) < 5e-4,
  max(abs(st$time    - c(2.436, 3.556, 4.647, 6.823))) < 5e-4)
dE_pub <- exp(log(0.75) + qnorm(0.0005) * sqrt(3 / st$events_control[1:3]))
stopifnot(max(abs(dE_pub - c(0.439, 0.509, 0.549))) < 5e-4)

# ---------------------------------------------------------------------------
# 27. Royston et al. (2011) Table 4: two-arm, three-stage designs, accrual
#     250 and 500 per year, I and D medians 1 and 2 years
# ---------------------------------------------------------------------------
t4 <- list(
  list(250, c(0.5, 0.25, 0.025), c(73, 140, 264), c(191, 283, 545)),
  list(250, c(0.2, 0.1, 0.025),  c(159, 217, 264), c(306, 375, 545)),
  list(250, c(0.1, 0.05, 0.025), c(217, 272, 264), c(375, 436, 545)),
  list(500, c(0.5, 0.25, 0.025), c(74, 141, 266), c(259, 374, 722)),
  list(500, c(0.2, 0.1, 0.025),  c(161, 220, 266), c(404, 487, 722)),
  list(500, c(0.1, 0.05, 0.025), c(220, 275, 266), c(487, 559, 722)))
for (d in t4) {
  st <- ss_mams_survival(arms = 2, accrual = d[[1]], alpha = d[[2]],
                         power = c(0.95, 0.95, 0.9), hr1 = 0.75,
                         surv_time = c(1, 2), method = "classic",
                         fwer = FALSE)$tables$stages
  stopifnot(identical(as.numeric(st$events_control), d[[3]]),
            identical(as.numeric(st$n_control), d[[4]]))
}

# ---------------------------------------------------------------------------
# 28. Updated algorithm: larger designs than classic, stage power reached;
#     regression values for a 4-arm, 3-stage design with I and D outcomes
# ---------------------------------------------------------------------------
up <- stamp(c(6, 5, 3, 2), method = "updated", fwer = FALSE)$tables$stages
cl <- stamp(c(6, 5, 3, 2), method = "classic", fwer = FALSE)$tables$stages
stopifnot(all(up$events_control >= cl$events_control),
          all(up$power >= c(0.95, 0.95, 0.95, 0.9)))
res <- ss_mams_survival(arms = 4, accrual = 2, alpha = c(0.5, 0.25, 0.025),
                        power = c(0.95, 0.95, 0.9), hr1 = c(0.5, 0.49),
                        surv_time = c(10, 26), surv_prob = c(0.25, 0.06),
                        corr = 1, time_unit = "week", fwer = FALSE)
st <- res$tables$stages
stopifnot(
  identical(as.numeric(st$events_control), c(13, 24, 44)),
  identical(as.numeric(st$events_total),   c(46, 87, 164)),
  identical(as.numeric(st$n_total),        c(67, 111, 195)),
  max(abs(st$time - c(33.141, 55.210, 97.241))) < 1e-3,
  max(abs(st$crit_hr - c(1.000, 0.817, 0.652))) < 5e-4,
  abs(res$operating$pw_alpha - 0.0234) < 2e-4,
  abs(res$operating$pw_power - 0.8707) < 2e-4)

# ---------------------------------------------------------------------------
# 29. Simulated FWER agrees with the exact value from inclusion-exclusion
#     over arm subsets (I = D, binding boundaries)
# ---------------------------------------------------------------------------
res <- ss_mams_survival(arms = 3, accrual = 100, alpha = c(0.4, 0.2, 0.025),
                        power = c(0.95, 0.95, 0.9), hr1 = 0.75,
                        surv_time = 2, n_sim = 2e5, seed = 11)
R <- res$correlation
q <- qnorm(1 - c(0.4, 0.2, 0.025))
exact <- 0
for (m in 1:2) {
  S <- kronecker(matrix(0.5, m, m) + diag(0.5, m), R)
  p <- mvtnorm::pmvnorm(lower = rep(q, m), upper = rep(Inf, 3 * m), corr = S,
                        algorithm = mvtnorm::GenzBretz(abseps = 1e-6))[1]
  exact <- exact + (-1)^(m + 1) * choose(2, m) * p
}
stopifnot(abs(res$operating$fwer - exact) < 4 * res$operating$fwer_se)

# ---------------------------------------------------------------------------
# 30. Efficacy boundaries (I = D): k-arms-passing probabilities sum to 1,
#     efficacy critical HR anchored on HR0, Haybittle-Peto default 0.0005
# ---------------------------------------------------------------------------
res <- ss_mams_survival(arms = 4, accrual = 200, alpha = c(0.5, 0.25, 0.025),
                        power = c(0.95, 0.95, 0.9), hr1 = 0.75, surv_time = 4,
                        efficacy = "hp", efficacy_stop = TRUE, n_sim = 1e5,
                        seed = 13)
st <- res$tables$stages
stopifnot(max(abs(rowSums(res$tables$arms_passing) - 1)) < 1e-12,
          all(st$alpha_eff[1:2] == 0.0005), is.na(st$alpha_eff[3]))
se <- sqrt(1 / st$events_control + 1 / (st$events_exper / 3))
stopifnot(max(abs(st$crit_hr_eff[1:2] -
                    exp(qnorm(0.0005) * se[1:2]))) < 1e-3)

# ---------------------------------------------------------------------------
# 31. Harmful direction (hr1 > hr0): minimal events reaching each stage power
# ---------------------------------------------------------------------------
st <- ss_mams_survival(arms = 3, accrual = 200, alpha = c(0.5, 0.25, 0.025),
                       power = c(0.95, 0.95, 0.9), hr1 = 1 / 0.75,
                       surv_time = 4, fwer = FALSE)$tables$stages
stopifnot(all(st$power >= c(0.95, 0.95, 0.9)),
          all(st$power - c(0.95, 0.95, 0.9) < 0.005))

# ---------------------------------------------------------------------------
# 32. Other design paths: single stage, accrual stop, FWER control,
#     two arms; object integrity and report wording
# ---------------------------------------------------------------------------
r1 <- ss_mams_survival(arms = 4, accrual = 200, alpha = 0.025, power = 0.9,
                       hr1 = 0.75, surv_time = 4, fwer = FALSE)
stopifnot(nrow(r1$tables$stages) == 1, r1$n_total == r1$tables$stages$n_total)
r2 <- ss_mams_survival(arms = c(6, 6, 5, 4, 3), accrual = 87,
                       alpha = c(0.5, 0.25, 0.1, 0.05, 0.025),
                       power = c(0.95, 0.95, 0.95, 0.95, 0.9), hr1 = 0.75,
                       surv_time = c(8, 16), ratio = 0.5, corr = 0.5,
                       accrual_stop = 30, time_unit = "quarter", fwer = FALSE)
stopifnot(r2$tables$stages$n_total[5] == 2610,
          any(grepl("Recruitment stops", r2$notes)))
r3 <- ss_mams_survival(arms = 4, accrual = 200, alpha = c(0.5, 0.25, 0.025),
                       power = c(0.95, 0.95, 0.9), hr1 = 0.75, surv_time = 4,
                       fwer_control = 0.025, n_sim = 1e5, seed = 17)
stopifnot(abs(r3$operating$fwer - 0.025) < 0.002,
          r3$operating$alpha_final_fwer < 0.025)
r4 <- ss_mams_survival(arms = 2, accrual = 200, alpha = c(0.3, 0.025),
                       power = c(0.95, 0.9), hr1 = 0.75, surv_time = c(2, 4))
stopifnot(res$endpoint == "mams_survival", r4$outcomes == "I_D",
          abs(rowSums(r4$tables$arms_passing)[1] - 1) < 1e-12)
txt <- report(res)
stopifnot(grepl("multi-arm multi-stage", txt), grepl("control-arm events", txt),
          grepl("familywise error rate", txt))
df <- as.data.frame(res)
stopifnot(df$n_total == res$n_total,
          df$events_total == res$tables$stages$events_total[3])

# ---------------------------------------------------------------------------
# 33. Time-to-event MAMS input validation
# ---------------------------------------------------------------------------
expect_error(ss_mams_survival(arms = c(4, 5), accrual = 100,
                              alpha = c(0.5, 0.025), power = c(0.95, 0.9),
                              hr1 = 0.75, surv_time = 2))      # arms increase
expect_error(ss_mams_survival(arms = 3, accrual = 100, alpha = c(0.5, 0.025),
                              power = 0.9, hr1 = 0.75,
                              surv_time = 2))                  # power length
expect_error(ss_mams_survival(arms = 3, accrual = 100, alpha = c(0.5, 0.025),
                              power = c(0.95, 0.9), hr1 = 1,
                              surv_time = 2))                  # hr1 == hr0
expect_error(ss_mams_survival(arms = 3, accrual = 100, alpha = c(0.5, 0.025),
                              power = c(0.95, 0.9), hr1 = 0.75,
                              surv_time = c(2, 4), efficacy = "hp",
                              fwer = FALSE))                   # efficacy, I != D
expect_error(ss_mams_survival(arms = 3, accrual = 100, alpha = c(0.5, 0.025),
                              power = c(0.95, 0.9), hr1 = 0.75, surv_time = 2,
                              n_sim = 1000))                   # too few sims

# ===========================================================================
# Survival endpoints (v0.4.0)
# ===========================================================================

near <- function(x, y, tol) all(abs(x - y) < tol)

# ---------------------------------------------------------------------------
# 34. Hazard rates and event probabilities
# ---------------------------------------------------------------------------
stopifnot(near(hazard_rate(median = 12), log(2) / 12, tol),
          near(exp(-2 * hazard_rate(surv = 0.7, time = 2)), 0.7, tol))
# closed form against direct integration over the entry time
direct <- integrate(function(u) {
  total <- 0.3 - log(1 - 0.1)
  0.3 / total * (1 - exp(-total * (2 + 3 * u)))
}, 0, 1)$value
stopifnot(near(event_probability(0.3, accrual = 3, followup = 2, loss = 0.1),
               direct, 1e-8),
          near(event_probability(0.3, 0, 2), 1 - exp(-0.6), tol))

# ---------------------------------------------------------------------------
# 35. One hazard rate: Jung (2013) example, 77 participants, power 0.90
# ---------------------------------------------------------------------------
stopifnot(near(power_one_hazard(77, 0.462, 0.693, accrual = 77 / 60,
                                followup = 1, alpha = 0.1, sides = 1),
               0.902, 0.001))
r <- ss_one_hazard(0.315, 0.45, accrual = 1, followup = 1)
events_needed <- (qnorm(0.975) + qnorm(0.9))^2 / log(0.7)^2
stopifnot(r$n_total == ceiling(events_needed /
                                 event_probability(0.315, 1, 1)))

# ---------------------------------------------------------------------------
# 36. Logrank, proportional hazards: Wu (2018) design, survival 0.6 vs 0.5 at
#     3 years, accrual 5, follow-up 3, one-sided 0.05, power 0.90. Published
#     totals 576 (Freedman), 571 (Rubinstein) and 567 (Schoenfeld).
# ---------------------------------------------------------------------------
wu <- function(m) ss_logrank(hazard_rate(surv = 0.6, time = 3),
                             hazard_rate(surv = 0.5, time = 3), accrual = 5,
                             followup = 3, sides = 1, method = m)$n_total
stopifnot(wu("freedman") == 576, abs(wu("rubinstein") - 571) <= 1,
          abs(wu("schoenfeld") - 567) <= 1)

# Freedman formula with event probabilities: Machin et al. (1997), 62 per
# group; Fayers and Machin (2016), 660 in total
r <- ss_logrank(-log(0.5), -log(0.25), p_event1 = 0.5, p_event2 = 0.75,
                sides = 1, method = "freedman")
stopifnot(all(r$n == 62))
r <- ss_logrank(-log(0.75), -log(0.65), p_event1 = 0.25, p_event2 = 0.35,
                power = 0.8, method = "freedman")
stopifnot(r$n_total == 660)

# closed-form number of events (Schoenfeld)
r <- ss_logrank(0.2, 0.3, accrual = 2, followup = 2)
d <- 4 * (qnorm(0.975) + qnorm(0.9))^2 / log(2 / 3)^2
stopifnot(sum(r$events) >= d, sum(r$events) < d + 2)

# ---------------------------------------------------------------------------
# 37. Lachin and Foulkes (1986): 378 participants, power 0.90
# ---------------------------------------------------------------------------
stopifnot(near(power_logrank_lachin(189, hazard1 = 0.2, hazard2 = 0.3,
                                    accrual = 3, followup = 2, sides = 1),
               0.90, 0.002))
# entry pattern: close to uniform gives the uniform result; late entry gives
# fewer events and lower power
lf <- function(m) power_logrank_lachin(150, hazard1 = 0.2, hazard2 = 0.3,
                                       accrual = 3, followup = 1,
                                       median_entry = m)
stopifnot(near(lf(0.5001), lf(0.5), 1e-4), lf(0.7) < lf(0.5),
          lf(0.3) > lf(0.5))

# ---------------------------------------------------------------------------
# 38. Lakatos (1988): 139 participants, power 0.90
# ---------------------------------------------------------------------------
lak <- function(n1, n2) {
  power_logrank_lakatos(n1, n2, hazard1 = 0.5, hazard2 = 1, accrual = 0,
                        followup = 2, loss1 = 0.03, loss2 = 0.03,
                        noncompliance = 0.04, dropin = 0.05)
}
stopifnot(lak(70, 69) >= 0.9, lak(69, 68) < 0.9)
# proportional hazards: agrees with the exponential event probabilities, and
# uniform entry equals an entry pattern with equal parts
r <- ss_logrank_lakatos(0.2, 0.3, accrual = 2, followup = 3, loss1 = 0.1,
                        loss2 = 0.1)
stopifnot(near(r$events / r$n, c(event_probability(0.2, 2, 3, 0.1),
                                 event_probability(0.3, 2, 3, 0.1)), 1e-3))
a <- power_logrank_lakatos(100, hazard1 = c(0.4, 0.2), hazard2 = 0.4,
                           accrual = 2, followup = 2)
b <- power_logrank_lakatos(100, hazard1 = c(0.4, 0.2), hazard2 = 0.4,
                           accrual = 2, followup = 2, entry = c(1, 1, 1))
stopifnot(near(a, b, 1e-8))

# ---------------------------------------------------------------------------
# 39. Cox model: Chow, Shao and Wang (2008, p. 179), about 200 in total for
#     superiority by a margin and 171 (172 here, two equal groups) in total for equivalence (the book calls
#     these totals sizes per group). Mirror designs agree.
# ---------------------------------------------------------------------------
r <- ss_cox(exp(0.3), 0.8, 0.8, "noninferiority", margin = 2, power = 0.8,
            alpha = 0.05)
m <- ss_cox(1 / 2, 0.8, 0.8, "superiority_margin", margin = exp(-0.3),
            power = 0.8, alpha = 0.05)
e <- ss_cox(1, 0.8, 0.8, "equivalence", margin = exp(0.5), power = 0.8,
            alpha = 0.05)
stopifnot(r$n_total == 200, r$n_total == m$n_total, all(e$n == 86))
# superiority equals the Schoenfeld logrank formula
stopifnot(near(power_cox(100, hr = 0.7, p_event1 = 0.5, p_event2 = 0.6),
               power_logrank(100, hr = 0.7, p_event1 = 0.5, p_event2 = 0.6),
               tol))

# ---------------------------------------------------------------------------
# 40. Non-inferiority logrank: 499 events and 1889 participants with
#     formula 11.3 of Jung (2013), integrated numerically in
#     inst/validation/run-validation.R
# ---------------------------------------------------------------------------
r <- ss_logrank_ni(margin = 1.3, hazard2 = 0.0446, accrual = 3.8,
                   followup = 5, alpha = 0.05)
stopifnot(abs(r$n_total - 1889) <= 1, round(sum(r$events)) == 499)

# ---------------------------------------------------------------------------
# 41. Paired survival: Jung (2008) 106 and 121 pairs (107 and 122 when the
#     power must reach 0.90); Su et al. (2014) 37 pairs; no follow-up after
#     the last entry, Jung (2008) 78 pairs (79 here)
# ---------------------------------------------------------------------------
pairs <- function(...) ss_paired_survival(...)$n_total
stopifnot(pairs(0.3, 0.5, 0.9, 3, 2) == 107,
          pairs(0.3, 0.5, 0.9, 3, 2, loss = 1 - exp(-0.1)) == 122,
          pairs(0.35, 0.5, 0.3, 3, 2, loss = 1 - exp(-0.1), test = "km",
                power = 0.8) == 37,
          pairs(0.35, 0.5, 0.3, 3, 0, power = 0.8) == 79)
# theta close to 1 (independence): pairs behave like two separate groups
paired <- power_paired_survival(200, 0.3, 0.4, 0.999, 3, 2)
separate <- power_logrank(200, hr = 0.75,
                          p_event1 = event_probability(0.3, 3, 2),
                          p_event2 = event_probability(0.4, 3, 2))
stopifnot(near(paired, separate, 0.01),
          near(frailty_correlation(0.999), 0, 0.01))

# ---------------------------------------------------------------------------
# 42. Win ratio: 1376 participants and power 0.789 in the vignette of the
#     WRestimates package (O'Donnell 2023); stratified power against a direct
#     calculation; one stratum equals no stratum
# ---------------------------------------------------------------------------
stopifnot(ss_win_ratio(1.25, p_tie = 0.1)$n_total == 1376,
          near(power_win_ratio(500, win_ratio = 1.25, p_tie = 0.1), 0.789,
               0.0005))
wr <- (1.5 * 0.31 + 2.2 * 0.32) / (1.5 * 0.19 + 2.2 * 0.18)
v <- 16 * (1.5^2 + 2.2^2) * 100 / (3.7 * 100)^2
stopifnot(near(power_win_ratio(c(50, 50), win_ratio = c(31 / 19, 32 / 18),
                               p_tie = 0.5, weights = c(1.5, 2.2),
                               sides = 1),
               pnorm(log(wr) / sqrt(v) - qnorm(0.95)), tol),
          near(power_win_ratio(c(60, 90), win_ratio = c(1.5, 1.5)),
               power_win_ratio(150, win_ratio = 1.5), tol))
r <- ss_win_ratio(c(1.5, 1.6, 1.5), p_tie = 0.3, ratio = 2)
stopifnot(nrow(r$tables$strata) == 3, sum(r$tables$strata$n1) == r$n[1],
          all(r$tables$strata$n2 == 2 * r$tables$strata$n1))

# ---------------------------------------------------------------------------
# 43. Survival results: smallest n, unequal groups, methods, dropout
# ---------------------------------------------------------------------------
r <- ss_logrank(0.2, 0.3, accrual = 2, followup = 2, ratio = 0.5,
                dropout = 0.1)
pw <- function(n1) power_logrank(n1, ceiling(n1 / 2), hr = 2 / 3,
                                 p_event1 = event_probability(0.2, 2, 2),
                                 p_event2 = event_probability(0.3, 2, 2))
stopifnot(pw(r$n[[1]]) >= 0.9, pw(r$n[[1]] - 1) < 0.9,
          r$n_enrolled == sum(ceiling(r$n / 0.9)))
all_survival <- list(
  ss_one_hazard(0.315, 0.45, 1, 1), r,
  ss_logrank_lachin(0.2, 0.3, 2, 2, median_entry = 0.6),
  ss_logrank_lakatos(c(0.4, 0.2), 0.4, 1, 2),
  ss_cox(1, 0.4, 0.4, "noninferiority", 1.3),
  ss_logrank_ni(1.3, 1, 0.3, 2, 2),
  ss_paired_survival(0.3, 0.5, 0.6, 2, 2), ss_win_ratio(1.4, 0.1))
for (x in all_survival) {
  stopifnot(inherits(x, "clinss_result"), x$power_achieved >= x$power_target,
            is.character(report(x)), length(report(x)) == 1,
            nrow(as.data.frame(x)) == 1)
  invisible(capture.output(print(x), summary(x)))
}
stopifnot(grepl("pairs", report(all_survival[[7]])),
          grepl("events are expected", report(r)))

# ---------------------------------------------------------------------------
# 44. Survival input validation
# ---------------------------------------------------------------------------
expect_error(hazard_rate(surv = 0.5))                          # no time
expect_error(ss_logrank(0.2, 0.2, 1, 1))                       # equal hazards
expect_error(ss_logrank(0.2, 0.3))                             # no accrual
expect_error(ss_logrank(0.2, 0.3, 1, 1, sides = 3))            # bad sides
expect_error(ss_cox(1.4, 0.5, 0.5, "noninferiority", 1.3))     # outside margin
expect_error(ss_cox(0.7, 0.5, 0.5, "superiority_margin", 1.2)) # margin side
expect_error(ss_cox(1, 0.5, 0.5, "equivalence", 0.8))          # margin side
expect_error(ss_logrank_lakatos(0.4, 0.4, 1, 2))               # no effect
expect_error(ss_logrank_lakatos(0.2, 0.4, 1, 2, loss1 = 1))    # bad loss
expect_error(ss_paired_survival(0.3, 0.5, 1.2, 1, 2))          # bad theta
expect_error(ss_win_ratio(1))                                  # no effect
expect_error(ss_win_ratio(c(1.5, 1.4), weights = 1))           # bad weights

# ===========================================================================
# Confidence intervals (v0.5.0)
# ===========================================================================

# ---------------------------------------------------------------------------
# 45. One mean and paired means: intervals agree with t.test(); published
#     sizes 9 and 4 (Moore and McCabe 1999) and 217 (Illowsky and Dean 2023)
# ---------------------------------------------------------------------------
x <- c(5.1, 4.2, 6.3, 5.8, 4.9, 7.0, 5.5)
stopifnot(near(ci_one_mean(7, sd(x), mean(x))[2:3], t.test(x)$conf.int, tol),
          near(ci_one_mean(7, sd(x), mean(x), interval = "lower")[["lower"]],
               t.test(x, alternative = "greater")$conf.int[1], tol),
          ss_ci_one_mean(width = 4, sd = 3, known_sd = TRUE)$n_total == 9,
          ss_ci_one_mean(width = 6, sd = 3, known_sd = TRUE)$n_total == 4,
          ss_ci_one_mean(width = 4, sd = 15, known_sd = TRUE)$n_total == 217)
stopifnot(ss_ci_paired_means(6, 9.6)$n_total == ss_ci_one_mean(6, 9.6)$n_total)

# ---------------------------------------------------------------------------
# 46. Two means: intervals agree with t.test(); Zar (1984) half-width 0.88;
#     Moore and McCabe (1999, p. 544), unequal variances, 1.2 to 18.7
# ---------------------------------------------------------------------------
y <- c(3.9, 5.0, 4.4, 6.1, 3.2)
for (eq in c(TRUE, FALSE)) {
  stopifnot(near(ci_two_means(7, 5, sd(x), sd(y), mean(x) - mean(y),
                              equal_var = eq)[2:3],
                 t.test(x, y, var.equal = eq)$conf.int, tol))
}
stopifnot(near(ci_two_means(6, 7, 0.7206)[["upper"]], 0.88, 0.005))
stopifnot(near(ci_two_means(21, 23, 11.01, 17.15, 51.48 - 41.52,
                            equal_var = FALSE)[2:3], c(1.2, 18.7), 0.05))
half <- function(n1) ci_two_means(n1, sd1 = 11.01, sd2 = 17.15,
                                  equal_var = FALSE)[["upper"]]
n1 <- ss_ci_two_means(2 * 8.72, 11.01, 17.15, equal_var = FALSE)$n[[1]]
stopifnot(half(n1) <= 8.72, half(n1 - 1) > 8.72)

# ---------------------------------------------------------------------------
# 47. Stratified designs: Yamane (1967), 432 for a mean; for a proportion the
#     formula of p. 155 gives 1200 (the book prints 1220, a slip in the last
#     division); stratum sizes are rounded up here
# ---------------------------------------------------------------------------
r <- ss_ci_stratified_mean(6, c(600, 300, 100), c(20, 30, 50),
                           conf_level = 0.9973)
stopifnot(r$n_total >= 432, r$n_total <= 434)
r <- ss_ci_stratified_proportion(0.06, c(2000, 3000, 5000),
                                 c(0.10, 0.15, 0.20), conf_level = 0.9973)
stopifnot(r$n_total == 1200, all(r$tables$strata$n == c(240, 360, 600)))
# one very large stratum gives the simple z interval
stopifnot(near(ci_stratified_mean(50, 1e9, 10), ci_one_mean(50, 10,
                                                            known_sd = TRUE),
               1e-6))
# optimal allocation never needs more than the others
sizes <- vapply(c("optimal", "proportional", "equal"), function(a) {
  ss_ci_stratified_mean(2, c(14000, 18000, 6000, 10000), c(10, 15, 20, 30),
                        allocation = a)$n_total
}, 0L)
stopifnot(sizes[1] <= sizes[2], sizes[1] <= sizes[3])

# ---------------------------------------------------------------------------
# 48. One proportion: intervals agree with binom.test() and prop.test();
#     NIST handbook, 4 of 20 at 90%, 0.071354 to 0.401029; published sizes
#     29 (Newcombe 1998) and 299 (Lachin 2000, no event)
# ---------------------------------------------------------------------------
stopifnot(near(ci_one_proportion(40, 0.3)[2:3], binom.test(12, 40)$conf.int,
               tol),
          near(ci_one_proportion(40, 0.3, method = "wilson")[2:3],
               prop.test(12, 40, correct = FALSE)$conf.int, tol),
          near(ci_one_proportion(40, 0.3, method = "wilson_cc")[2:3],
               prop.test(12, 40)$conf.int, tol))
stopifnot(near(ci_one_proportion(20, 4 / 20, conf_level = 0.9)[2:3],
               c(0.071354, 0.401029), 2e-6),
          ss_ci_one_proportion(0.2 - 0.0713, 0.2, interval = "lower",
                               conf_level = 0.95)$n_total == 20,
          ss_ci_one_proportion(0.1945, 1 / 29,
                               method = "wilson_cc")$n_total == 29,
          ss_ci_one_proportion(0.01, 0, interval = "upper")$n_total == 299)

# ---------------------------------------------------------------------------
# 49. Difference between two proportions: Newcombe (1998), 9/10 vs 3/10;
#     Gart and Nam (1990), 7/25 vs 2/25; Wald intervals from prop.test()
# ---------------------------------------------------------------------------
lim <- function(m) ci_two_proportions(10, 10, 0.9, 0.3, method = m)[2:3]
stopifnot(near(lim("newcombe"), c(0.1705, 0.8090), 1e-4),
          near(lim("newcombe_cc"), c(0.1013, 0.8387), 1e-4),
          near(lim("mn"), c(0.1700, 0.8406), 1e-4))
w <- ci_two_proportions(25, 25, 7 / 25, 2 / 25, method = "gn")
stopifnot(near(w[["upper"]] - w[["lower"]], 0.428, 5e-4))
for (cc in c(TRUE, FALSE)) {
  stopifnot(near(ci_two_proportions(80, 60, 0.6, 0.4,
                                    method = if (cc) "wald_cc" else
                                      "wald")[2:3],
                 prop.test(c(48, 24), c(80, 60), correct = cc)$conf.int, tol))
}
# score limits solve the test equation
u <- ci_two_proportions(80, 60, 0.6, 0.4, method = "fm")[["upper"]]
pt <- clinss:::fm_restricted_mle(0.6, 0.4, 80, 60, u)
stopifnot(near((u - 0.2) / sqrt(sum(pt * (1 - pt) / c(80, 60))),
               qnorm(0.975), 1e-6))

# ---------------------------------------------------------------------------
# 50. Ratio of two proportions: Gart and Nam (1988), 6/10 vs 6/20; Katz et
#     al. (1978), lower limit 0.97
# ---------------------------------------------------------------------------
lim <- function(m) ci_ratio_proportions(10, 20, 0.6, 0.3, method = m)[2:3]
stopifnot(near(lim("log_half"), c(0.88, 4.32), 0.006),
          near(lim("fm"), c(0.84, 4.59), 0.006),
          near(lim("gn"), c(0.82, 4.95), 0.006))
stopifnot(near(ci_ratio_proportions(225, 111, 1.596078 * 0.153153, 0.153153,
                                    conf_level = 0.975,
                                    interval = "lower")[["lower"]], 0.97,
               0.005))

# ---------------------------------------------------------------------------
# 51. Paired proportions: published widths for Newcombe (0.273), Wald
#     (0.2716), Wald with correction (0.3116), Agresti-Min (0.22) and
#     Bonett-Price (0.163)
# ---------------------------------------------------------------------------
paired_width <- function(p11, p10, p01, n, m) {
  p1 <- p11 + p10
  p2 <- p11 + p01
  corr <- (p11 - p1 * p2) / sqrt(p1 * (1 - p1) * p2 * (1 - p2))
  z <- ci_paired_proportions(n, p1, p2, corr, method = m)
  z[["upper"]] - z[["lower"]]
}
stopifnot(near(paired_width(0.40, 0.24, 0.04, 50, "newcombe"), 0.273, 5e-4),
          near(paired_width(0.40, 0.24, 0.04, 50, "wald"), 0.2716, 5e-5),
          near(paired_width(0.36, 0.24, 0.04, 50, "wald_cc"), 0.3116, 5e-5),
          near(paired_width(0.40, 8 / 86, 16 / 86, 86, "agresti_min"), 0.22,
               0.005),
          near(paired_width(0.40, 0.25, 0.11, 200, "bonett_price"), 0.163,
               0.001))

# ---------------------------------------------------------------------------
# 52. Vaccine efficacy: O'Neill (1988), and the formulas of the World Health
#     Organization calculator (2021) over a grid
# ---------------------------------------------------------------------------
stopifnot(ss_ci_ve_cohort(0.24, 0.8, 0.005)$n[[1]] == 14224,
          abs(ss_ci_ve_case_control(0.24, 0.8, 0.2, ratio = 4)$n[[1]] - 280)
          <= 1)
for (ve in c(0.5, 0.7, 0.9)) for (width in c(0.1, 0.2)) {
  d <- log((width + sqrt(width^2 + 4 * (1 - ve)^2)) / (2 * (1 - ve)))
  for (p in c(0.02, 0.10, 0.30)) {
    who <- (qnorm(0.975) / d)^2 * ((1 + 1 / (1 - ve)) / p - 2)
    stopifnot(ss_ci_ve_cohort(width, ve, p)$n[[1]] == ceiling(who))
    a <- p * (1 - ve) / (1 - p * ve)
    for (controls in 1:4) {
      who <- (qnorm(0.975) / d)^2 *
        (1 / (a * (1 - a)) + 1 / (controls * p * (1 - p)))
      stopifnot(ss_ci_ve_case_control(width, ve, p,
                                      ratio = controls)$n[[1]] ==
                  ceiling(who))
    }
  }
}
# efficacy limits mirror the ratio limits; score limit solves its equation
r1 <- ci_ratio_proportions(500, 500, 0.03, 0.1, method = "mn")
v1 <- ci_ve_cohort(500, 500, 0.7, 0.1, method = "mn")
stopifnot(near(v1[["lower"]], 1 - r1[["upper"]], 1e-8))
or <- 1 - ci_ve_case_control(100, 200, 0.7, 0.4, method = "fm")[["lower"]]
p1 <- 0.4 * 0.3 / (1 - 0.4 * 0.7)
pt <- clinss:::restricted_odds(p1, 0.4, 100, 200, or)
stopifnot(near(pt[1] * (1 - pt[2]) / (pt[2] * (1 - pt[1])), or, 1e-8),
          near(100 * pt[1] + 200 * pt[2], 100 * p1 + 80, 1e-8),
          near((pt[1] - p1) * 100 * sqrt(1 / (100 * pt[1] * (1 - pt[1])) +
                                           1 / (200 * pt[2] * (1 - pt[2]))),
               qnorm(0.975), 1e-6))

# ---------------------------------------------------------------------------
# 53. ROC curve and hazard rate: standard error of Hanley and McNeil written
#     out; Nelson (1982), 10 events
# ---------------------------------------------------------------------------
A <- 0.8
se <- sqrt((A * (1 - A) + 59 * (A / (2 - A) - A^2) +
              39 * (2 * A^2 / (1 + A) - A^2)) / (60 * 40))
stopifnot(near(ci_auc(60, 40, A)[["lower"]], A - qnorm(0.975) * se, tol))
r <- ss_ci_hazard(0.000069, 0.000164, conf_level = 0.9, interval = "upper")
stopifnot(r$events == 10,
          near(ci_hazard(20, 0.5)[["upper"]], 0.5 * qchisq(0.975, 40) / 40,
               tol),
          ss_ci_hazard(0.4, 1, p_event = 0.8)$n_total == 120)

# ---------------------------------------------------------------------------
# 54. Confidence interval results: target reached, smallest n, all methods,
#     all interval types, print, report and data frame
# ---------------------------------------------------------------------------
all_ci <- c(
  lapply(c("exact", "wilson", "wilson_cc", "wald", "wald_cc"), function(m)
    ss_ci_one_proportion(0.1, 0.2, method = m)),
  lapply(c("newcombe", "newcombe_cc", "mn", "fm", "gn", "wald", "wald_cc"),
         function(m) ss_ci_two_proportions(0.2, 0.6, 0.4, method = m,
                                           ratio = 2)),
  lapply(c("log", "log_half", "mn", "fm", "gn"), function(m)
    ss_ci_ratio_proportions(0.5, 0.6, 0.4, method = m)),
  lapply(c("log", "log_half", "mn", "fm", "gn"), function(m)
    ss_ci_ve_cohort(0.2, 0.7, 0.1, method = m)),
  lapply(c("log", "log_half", "mn", "fm"), function(m)
    ss_ci_ve_case_control(0.2, 0.7, 0.4, method = m)),
  lapply(c("newcombe", "agresti_min", "bonett_price", "wald", "wald_cc"),
         function(m) ss_ci_paired_proportions(0.2, 0.6, 0.5, 0.3,
                                              method = m)),
  lapply(c("lower", "upper"), function(i) ss_ci_auc(0.05, 0.8, interval = i)),
  list(ss_ci_one_mean(10, 28, dropout = 0.1), ss_ci_two_means(10, 20),
       ss_ci_paired_means(10, 28, interval = "lower"),
       ss_ci_stratified_mean(4, c(500, 900), c(10, 12)),
       ss_ci_stratified_proportion(0.1, c(500, 900), c(0.2, 0.3)),
       ss_ci_hazard(0.4, 1)))
for (x in all_ci) {
  stopifnot(inherits(x, "clinss_result"),
            x$width_achieved <= x$width_target * (1 + 1e-9),
            x$width_achieved > 0.8 * x$width_target,
            length(report(x)) == 1, nrow(as.data.frame(x)) == 1)
  invisible(capture.output(print(x), summary(x)))
}
stopifnot(grepl("two-sided 95% confidence interval", report(all_ci[[1]])))
w <- function(n) diff(ci_two_proportions(n, 2 * n, 0.6, 0.4)[2:3])
n1 <- all_ci[[6]]$n[[1]]
stopifnot(w(n1) <= 0.2, w(n1 - 1) > 0.2)

# ---------------------------------------------------------------------------
# 55. Confidence interval input validation
# ---------------------------------------------------------------------------
expect_error(ss_ci_one_mean(width = 0, sd = 1))                # zero width
expect_error(ss_ci_one_mean(width = 1, sd = 1, conf_level = 95))
expect_error(ss_ci_one_proportion(0.1, 0, method = "wald"))    # p = 0
expect_error(ss_ci_one_proportion(0.1, 1.2))                   # bad p
expect_error(ss_ci_paired_proportions(0.1, 0.7, 0.41, 0.62))   # impossible
expect_error(ss_ci_stratified_mean(1, c(100, 200), 5))         # lengths
expect_error(ci_stratified_mean(c(150, 10), c(100, 200), c(5, 5)))
expect_error(ss_ci_ve_cohort(0.1, 1, 0.1))                     # efficacy 1
expect_error(ss_ci_hazard(0.1, 1, p_event = 0))                # no event

# ===========================================================================
# Report wording and closed forms (v0.6.0)
# ===========================================================================

# ---------------------------------------------------------------------------
# 56. Means and proportions: every hypothesis and test gives a report, and
#     one-sample z designs match the closed form for all four hypotheses
# ---------------------------------------------------------------------------
designs <- list(superiority = c(5, 0), noninferiority = c(1, 3),
                superiority_margin = c(6, 3), equivalence = c(0, 3))
for (h in names(designs)) {
  effect <- designs[[h]][1]
  margin <- if (h == "superiority") NULL else designs[[h]][2]
  for (test in c("t", "z")) {
    two <- ss_two_means(effect, 10, hypothesis = h, margin = margin,
                        test = test)
    one <- ss_one_mean(effect, 10, hypothesis = h, margin = margin,
                       test = test)
    paired <- ss_paired_means(effect, 10, hypothesis = h, margin = margin,
                              test = test)
    stopifnot(grepl("difference in means", report(two)),
              grepl("reference mean", report(one)),
              grepl("pairs", report(paired)), one$n_total == paired$n_total)
  }
  distance <- switch(h, superiority = 5, noninferiority = 4, 3)
  beta <- if (h == "equivalence") 0.05 else 0.1
  a <- 0.025   # one-sided level, or half of the two-sided default of 0.05
  stopifnot(one$n_total ==
              ceiling((qnorm(1 - a) + qnorm(1 - beta))^2 * 100 / distance^2))

  p <- switch(h, superiority = 0.6, superiority_margin = 0.7, 0.45)
  margin <- if (h == "superiority") NULL else 0.1
  two <- ss_two_proportions(p, 0.45, hypothesis = h, margin = margin)
  stopifnot(grepl("control group", report(two)))
  for (test in c("exact", "z")) {
    one <- ss_one_proportion(p, 0.45, hypothesis = h, margin = margin,
                             test = test)
    stopifnot(one$power_achieved >= 0.9, grepl("reference", report(one)))
  }
}

# default significance level: 0.05 for superiority, 0.025 otherwise
stopifnot(
  ss_two_means(5, 10)$alpha == 0.05, ss_one_mean(5, 10)$alpha == 0.05,
  ss_paired_means(5, 10)$alpha == 0.05,
  ss_two_proportions(0.6, 0.4)$alpha == 0.05,
  ss_one_proportion(0.6, 0.4)$alpha == 0.05, one$alpha == 0.025,
  two$alpha == 0.025, paired$alpha == 0.025,
  power_two_means(86, effect = 5, sd = 10) ==
    power_two_means(86, effect = 5, sd = 10, alpha = 0.05),
  power_two_proportions(130, p1 = 0.6, p2 = 0.4) ==
    power_two_proportions(130, p1 = 0.6, p2 = 0.4, alpha = 0.05),
  power_one_proportion(56, 0.35, 0.2) ==
    power_one_proportion(56, 0.35, 0.2, alpha = 0.05))

# ---------------------------------------------------------------------------
# 57. One proportion with a margin, exact test: rejection region found by
#     direct search over all outcomes
# ---------------------------------------------------------------------------
exact_power <- function(n, p, limit, alpha = 0.025) {
  tail <- pbinom(0:n - 1, n, limit, lower.tail = FALSE)
  sum(dbinom(0:n, n, p)[tail <= alpha])
}
stopifnot(near(power_one_proportion(120, 0.45, 0.45,
                                    hypothesis = "noninferiority",
                                    margin = 0.1),
               exact_power(120, 0.45, 0.35), 1e-10),
          near(power_one_proportion(120, 0.7, 0.45,
                                    hypothesis = "superiority_margin",
                                    margin = 0.1),
               exact_power(120, 0.7, 0.55), 1e-10))
low <- pbinom(0:300, 300, 0.55)
high <- pbinom(0:300 - 1, 300, 0.35, lower.tail = FALSE)
stopifnot(near(power_one_proportion(300, 0.45, 0.45,
                                    hypothesis = "equivalence",
                                    margin = 0.1),
               sum(dbinom(0:300, 300, 0.45)[low <= 0.025 & high <= 0.025]),
               1e-10))

cat("All clinss tests passed.\n")
