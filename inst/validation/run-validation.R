# Recalculates every reference value of the validation dossier and writes
# validation-results.md in the current folder. Run time: less than one
# minute.
#
#   source(system.file("validation", "run-validation.R", package = "clinss"))
#
# Each call to compare() gives the function, the source of the expected value,
# the expected and calculated values, and the largest accepted difference.

library(clinss)
library(stats)

rows <- NULL
compare <- function(fun, source, expected, calculated, tolerance = 0) {
  expected <- as.numeric(expected)
  calculated <- as.numeric(calculated)
  difference <- max(abs(expected - calculated))
  text <- function(x) {
    if (length(x) > 4) return(paste(length(x), "values"))
    paste(format(round(x, 4), trim = TRUE, drop0trailing = TRUE,
                 scientific = FALSE), collapse = ", ")
  }
  rows <<- rbind(rows, data.frame(
    id = NROW(rows) + 1, fun = fun, source = source,
    expected = text(expected), calculated = text(calculated),
    difference = format(signif(difference, 2), scientific = difference < 1e-4
                        && difference > 0),
    tolerance = format(tolerance, scientific = tolerance < 1e-4 &&
                         tolerance > 0),
    result = if (difference <= tolerance) "Pass" else "FAIL"))
}

# Means ----------------------------------------------------------------------
grid <- expand.grid(n = c(10, 50, 100), effect = c(2, 5), sd = c(8, 12))
compare("power_two_means", "stats::power.t.test, 12 designs",
        mapply(function(n, d, s) power.t.test(n, d, s, strict = TRUE)$power,
               grid$n, grid$effect, grid$sd),
        mapply(function(n, d, s) power_two_means(n, effect = d, sd = s,
                                                 alpha = 0.05),
               grid$n, grid$effect, grid$sd), 1e-6)
compare("ss_two_means", "Julious (2004), effect 5, SD 10, n per group",
        86, ss_two_means(5, 10, alpha = 0.05)$n[1])
compare("ss_two_means", "stats::power.t.test, effect 3, SD 9",
        ceiling(power.t.test(delta = 3, sd = 9, power = 0.8,
                             strict = TRUE)$n),
        ss_two_means(3, 9, power = 0.8, alpha = 0.05)$n[1])
compare("ss_one_mean", "stats::power.t.test, one sample",
        ceiling(power.t.test(delta = 5, sd = 10, power = 0.9, strict = TRUE,
                             type = "one.sample")$n),
        ss_one_mean(5, 10, alpha = 0.05)$n_total)
compare("ss_paired_means", "stats::power.t.test, paired",
        ceiling(power.t.test(delta = 4, sd = 9, power = 0.9, strict = TRUE,
                             type = "paired")$n),
        ss_paired_means(4, 9, alpha = 0.05)$n_total)
z <- qnorm(0.975) + qnorm(0.9)
compare("ss_two_means", "Closed form, non-inferiority, z-test",
        ceiling(2 * z^2 * 20^2 / 10^2),
        ss_two_means(0, 20, hypothesis = "noninferiority", margin = 10,
                     test = "z")$n[1])
compare("ss_two_means", "Closed form, equivalence, z-test",
        ceiling(2 * (qnorm(0.95) + qnorm(0.9))^2 * 10^2 / 5^2),
        ss_two_means(0, 10, power = 0.8, alpha = 0.05,
                     hypothesis = "equivalence", margin = 5,
                     test = "z")$n[1])

# Proportions ----------------------------------------------------------------
grid <- expand.grid(n = c(50, 100, 200), p1 = c(0.5, 0.6), p2 = c(0.3, 0.4))
compare("power_two_proportions", "stats::power.prop.test, 12 designs",
        mapply(function(n, a, b) power.prop.test(n, a, b, strict = TRUE)$power,
               grid$n, grid$p1, grid$p2),
        mapply(function(n, a, b) power_two_proportions(n, p1 = a, p2 = b,
                                                       alpha = 0.05),
               grid$n, grid$p1, grid$p2), 1e-6)
compare("ss_two_proportions", "stats::power.prop.test, 0.60 vs 0.40",
        ceiling(power.prop.test(p1 = 0.6, p2 = 0.4, power = 0.9,
                                strict = TRUE)$n),
        ss_two_proportions(0.6, 0.4, alpha = 0.05)$n[1])
# Farrington-Manning: variance under the margin found by direct maximisation
score_power <- function(n, p1, p2, margin, alpha) {
  loglik <- function(b) {
    p1 * log(b - margin) + (1 - p1) * log(1 - b + margin) +
      p2 * log(b) + (1 - p2) * log(1 - b)
  }
  b <- optimize(loglik, c(margin + 1e-9, 1 - 1e-9), maximum = TRUE,
                tol = 1e-12)$maximum
  a <- b - margin
  se0 <- sqrt((a * (1 - a) + b * (1 - b)) / n)
  se1 <- sqrt((p1 * (1 - p1) + p2 * (1 - p2)) / n)
  pnorm((p1 - p2 + margin - qnorm(1 - alpha) * se0) / se1)
}
compare("power_two_proportions",
        "Farrington-Manning with direct maximisation of the likelihood",
        c(score_power(276, 0.85, 0.85, 0.1, 0.025),
          score_power(86, 0.70, 0.65, 0.15, 0.025)),
        c(power_two_proportions(276, p1 = 0.85, p2 = 0.85, margin = 0.1,
                                hypothesis = "noninferiority"),
          power_two_proportions(86, p1 = 0.70, p2 = 0.65, margin = 0.15,
                                hypothesis = "noninferiority")), 1e-6)
n <- ss_one_proportion(0.35, 0.20, power = 0.8, alpha = 0.05,
                       sides = 1)$n_total
rejected <- vapply(0:n, function(x) {
  binom.test(x, n, 0.20, alternative = "greater")$p.value <= 0.05
}, TRUE)
compare("power_one_proportion", "stats::binom.test on every outcome",
        sum(dbinom(0:n, n, 0.35)[rejected]),
        power_one_proportion(n, 0.35, 0.20, alpha = 0.05, sides = 1), 1e-10)

# Multi-arm multi-stage, continuous --------------------------------------------
compare("mams_critical_value", "Wu et al. (2023), 2, 3 and 4 treatments",
        c(1.916, 2.062, 2.161),
        vapply(2:4, function(k) mams_critical_value(k, 0.05, 0.5), 0), 0.001)
table4 <- cbind(k = rep(2:4, each = 8),
                delta0 = rep(rep(c(0, 0.178), each = 4), 3),
                delta1 = rep(c(0.5, 0.545, 0.6, 0.7), 6),
                n = c(246, 207, 171, 126, 255, 213, 177, 129,
                      360, 304, 252, 184, 380, 316, 256, 188,
                      475, 400, 330, 245, 505, 420, 340, 250))
compare("ss_mams_means", "Wu et al. (2023), Table 4, 24 total sizes",
        table4[, "n"],
        apply(table4, 1, function(d) ss_mams_means(d[["delta1"]],
                                                   d[["delta0"]],
                                                   d[["k"]])$n_total))
b <- mams_boundaries(3, mams_critical_value(4, 0.05, 0.5))
compare("mams_boundaries", "Wu et al. (2023), Table 2, 6 boundaries",
        c(-0.630, 0.437, 2.161, 3.126, 3.092, 2.161), c(b$lower, b$upper),
        0.002)
corr <- matrix(0.5, 3, 3) + diag(0.5, 3)
compare("mams_critical_value", "Familywise error by mvtnorm::pmvnorm",
        0.95, mvtnorm::pmvnorm(upper = rep(mams_critical_value(3, 0.05, 0.5),
                                           3), corr = corr,
                               algorithm = mvtnorm::Miwa(steps = 1024)),
        1e-4)
d0 <- 0.5 / 3.8
compare("power_mams_means", "Published worked example, allocation 2:1:1:1",
        c(0.80754, 0.90125, 0.95191),
        vapply(c(116, 148, 180), function(n) {
          power_mams_means(n, 3, 2 / 3.8, d0, 0.5, 0.025, n_treat = n / 2)
        }, 0), 0.0005)

# Multi-arm multi-stage, time-to-event -----------------------------------------
stampede <- function(arms) {
  ss_mams_survival(arms = arms, accrual = 500,
                   alpha = c(0.5, 0.25, 0.1, 0.025),
                   power = c(0.95, 0.95, 0.95, 0.9), hr1 = 0.75,
                   surv_time = c(2, 4), ratio = 0.5, method = "classic",
                   fwer = FALSE)$tables$stages
}
s <- stampede(c(6, 5, 3, 2))
compare("ss_mams_survival", "Bratton et al. (2015), events and participants",
        c(113, 216, 334, 405, 343, 572, 612, 568, 1218, 1757, 2216, 3014),
        c(s$events_control, s$events_total, s$n_total))
compare("ss_mams_survival", "Bratton et al. (2015), critical hazard ratios",
        c(1.000, 0.924, 0.886, 0.845), s$crit_hr, 0.0005)
s <- stampede(c(6, 6, 6, 6))
compare("ss_mams_survival",
        "Blenkinsop and Choodari-Oskooei (2019), events and participants",
        c(113, 216, 334, 403, 343, 661, 1034, 1228, 1218, 1778, 2324, 3412),
        c(s$events_control, s$events_total, s$n_total))
two_arm <- function(accrual, alpha) {
  s <- ss_mams_survival(arms = 2, accrual = accrual, alpha = alpha,
                        power = c(0.95, 0.95, 0.9), hr1 = 0.75,
                        surv_time = c(1, 2), method = "classic",
                        fwer = FALSE)$tables$stages
  c(s$events_control, s$n_control)
}
compare("ss_mams_survival", "Royston et al. (2011), Table 4, two designs",
        c(73, 140, 264, 191, 283, 545, 220, 275, 266, 487, 559, 722),
        c(two_arm(250, c(0.5, 0.25, 0.025)),
          two_arm(500, c(0.1, 0.05, 0.025))))

# Survival -------------------------------------------------------------------
compare("hazard_rate", "Median 12: log(2) / 12", log(2) / 12,
        hazard_rate(median = 12), 1e-10)
total <- 0.3 - log(1 - 0.1)
compare("event_probability", "Numerical integration over the entry time",
        integrate(function(u) 0.3 / total * (1 - exp(-total * (2 + 3 * u))),
                  0, 1)$value,
        event_probability(0.3, accrual = 3, followup = 2, loss = 0.1), 1e-8)
compare("power_one_hazard", "Jung (2013), 77 participants, power 0.90", 0.90,
        power_one_hazard(77, 0.462, 0.693, accrual = 77 / 60, followup = 1,
                         alpha = 0.1, sides = 1), 0.005)
compare("ss_logrank",
        "Wu (2018), totals for Freedman, Rubinstein and Schoenfeld",
        c(576, 571, 567),
        vapply(c("freedman", "rubinstein", "schoenfeld"), function(m) {
          ss_logrank(hazard_rate(surv = 0.6, time = 3),
                     hazard_rate(surv = 0.5, time = 3), accrual = 5,
                     followup = 3, sides = 1, method = m)$n_total
        }, 0), 1)
compare("ss_logrank", "Machin et al. (1997), Freedman, n per group", 62,
        ss_logrank(-log(0.5), -log(0.25), p_event1 = 0.5, p_event2 = 0.75,
                   sides = 1, method = "freedman")$n[1])
compare("ss_logrank", "Fayers and Machin (2016), Freedman, total", 660,
        ss_logrank(-log(0.75), -log(0.65), p_event1 = 0.25, p_event2 = 0.35,
                   power = 0.8, method = "freedman")$n_total)
compare("power_logrank", "Schoenfeld formula written out",
        pnorm(sqrt(120 / 4) * log(1 / 0.6) - qnorm(0.975)),
        power_logrank(100, hr = 0.6, p_event1 = 0.5, p_event2 = 0.7), 1e-10)
compare("power_logrank_lachin",
        "Lachin and Foulkes (1986), 378 participants, power 0.90", 0.90,
        power_logrank_lachin(189, hazard1 = 0.2, hazard2 = 0.3, accrual = 3,
                             followup = 2, sides = 1), 0.005)
compare("ss_logrank_lakatos", "Lakatos (1988), total",
        139, ss_logrank_lakatos(0.5, 1, accrual = 0, followup = 2,
                                loss1 = 0.03, loss2 = 0.03,
                                noncompliance = 0.04, dropin = 0.05)$n_total,
        1)
compare("power_logrank_lakatos", "Lakatos (1988), 139 participants", 0.90,
        power_logrank_lakatos(70, 69, 0.5, 1, accrual = 0, followup = 2,
                              loss1 = 0.03, loss2 = 0.03,
                              noncompliance = 0.04, dropin = 0.05), 0.005)
compare("ss_cox", "Chow et al. (2008), equivalence, total", 171,
        ss_cox(1, 0.8, 0.8, "equivalence", margin = exp(0.5), power = 0.8,
               alpha = 0.05)$n_total, 1)
compare("ss_cox", "Chow et al. (2008), superiority by a margin, total", 200,
        ss_cox(exp(0.3), 0.8, 0.8, "noninferiority", margin = 2, power = 0.8,
               alpha = 0.05)$n_total)
compare("power_cox", "Schoenfeld logrank power, no margin",
        power_logrank(100, hr = 0.7, p_event1 = 0.5, p_event2 = 0.6),
        power_cox(100, hr = 0.7, p_event1 = 0.5, p_event2 = 0.6), 1e-10)
r <- ss_logrank_ni(margin = 1.3, hazard2 = 0.0446, accrual = 3.8,
                   followup = 5, alpha = 0.05)
# Jung (2013), formula 11.3, equal groups and equal hazards, integrated
# numerically: l hazard, a accrual, b follow-up, m margin
l <- 0.0446; a <- 3.8; b <- 5; m <- 1.3
seen <- function(t) pmin(1, (a + b - t) / a) * l * exp(-l * t)
total_time <- function(f) integrate(f, 0, a + b, rel.tol = 1e-10)$value
s0 <- total_time(function(t) m * seen(t) / (1 + m)^2)
s1 <- total_time(function(t) seen(t) / 4)
w <- total_time(function(t) (m - 1) * seen(t) / (2 * (1 + m)))
n <- (sqrt(s0) * qnorm(0.95) + sqrt(s1) * qnorm(0.90))^2 / w^2
compare("ss_logrank_ni",
        "Jung (2013), formula 11.3 integrated, events and participants",
        round(c(n * total_time(seen), ceiling(n))),
        c(round(sum(r$events)), r$n_total), 1)
compare("ss_paired_survival", "Jung (2008), pairs without and with loss",
        c(106, 121),
        c(ss_paired_survival(0.3, 0.5, 0.9, 3, 2)$n_total,
          ss_paired_survival(0.3, 0.5, 0.9, 3, 2,
                             loss = 1 - exp(-0.1))$n_total), 1)
compare("ss_paired_survival", "Su et al. (2014), Kaplan-Meier test, pairs",
        37, ss_paired_survival(0.35, 0.5, 0.3, 3, 2, loss = 1 - exp(-0.1),
                               test = "km", power = 0.8)$n_total)
compare("frailty_correlation", "Independence when theta is 1", 0,
        frailty_correlation(0.9999), 0.001)
compare("power_win_ratio", "O'Donnell (2023), WRestimates, 500 per group",
        0.789, power_win_ratio(500, win_ratio = 1.25, p_tie = 0.1), 0.0005)

# Confidence intervals: means --------------------------------------------------
x <- c(5.1, 4.2, 6.3, 5.8, 4.9, 7.0, 5.5)
y <- c(3.9, 5.0, 4.4, 6.1, 3.2)
compare("ci_one_mean", "stats::t.test", t.test(x)$conf.int,
        ci_one_mean(7, sd(x), mean(x))[2:3], 1e-8)
compare("ci_paired_means", "stats::t.test, paired",
        t.test(x[1:5], y, paired = TRUE)$conf.int,
        ci_paired_means(5, sd(x[1:5] - y), mean(x[1:5] - y))[2:3], 1e-8)
compare("ci_two_means", "stats::t.test, equal and unequal variances",
        c(t.test(x, y, var.equal = TRUE)$conf.int, t.test(x, y)$conf.int),
        c(ci_two_means(7, 5, sd(x), sd(y), mean(x) - mean(y))[2:3],
          ci_two_means(7, 5, sd(x), sd(y), mean(x) - mean(y),
                       equal_var = FALSE)[2:3]), 1e-8)
compare("ss_ci_one_mean",
        "Moore and McCabe (1999), two sizes; Illowsky and Dean (2023)",
        c(9, 4, 217),
        c(ss_ci_one_mean(4, 3, known_sd = TRUE)$n_total,
          ss_ci_one_mean(6, 3, known_sd = TRUE)$n_total,
          ss_ci_one_mean(4, 15, known_sd = TRUE)$n_total))
compare("ci_two_means", "Zar (1984), half-width", 0.88,
        ci_two_means(6, 7, 0.7206)[["upper"]], 0.005)
compare("ss_ci_stratified_mean", "Yamane (1967), total", 432,
        ss_ci_stratified_mean(6, c(600, 300, 100), c(20, 30, 50),
                              conf_level = 0.9973)$n_total, 2)

# Confidence intervals: proportions --------------------------------------------
compare("ci_one_proportion", "stats::binom.test and stats::prop.test",
        c(binom.test(12, 40)$conf.int,
          prop.test(12, 40, correct = FALSE)$conf.int,
          prop.test(12, 40)$conf.int),
        c(ci_one_proportion(40, 0.3)[2:3],
          ci_one_proportion(40, 0.3, method = "wilson")[2:3],
          ci_one_proportion(40, 0.3, method = "wilson_cc")[2:3]), 1e-6)
compare("ss_ci_one_proportion",
        "NIST handbook, 4 of 20; Newcombe (1998); Lachin (2000)",
        c(20, 29, 299),
        c(ss_ci_one_proportion(0.2 - 0.0713, 0.2, interval = "lower",
                               conf_level = 0.95)$n_total,
          ss_ci_one_proportion(0.1945, 1 / 29, method = "wilson_cc")$n_total,
          ss_ci_one_proportion(0.01, 0, interval = "upper")$n_total))
compare("ss_ci_stratified_proportion", "Yamane (1967), formula of p. 155, total",
        ceiling(10000 * 1362.5 / (100^2 + 1362.5)),
        ss_ci_stratified_proportion(0.06, c(2000, 3000, 5000),
                                    c(0.10, 0.15, 0.20),
                                    conf_level = 0.9973)$n_total)
limits <- function(m) ci_two_proportions(10, 10, 0.9, 0.3, method = m)[2:3]
compare("ci_two_proportions", "Newcombe (1998), 9/10 vs 3/10",
        c(0.1705, 0.8090), limits("newcombe"), 1e-4)
compare("ci_two_proportions", "Newcombe (1998), with correction",
        c(0.1013, 0.8387), limits("newcombe_cc"), 1e-4)
compare("ci_two_proportions", "Newcombe (1998), Miettinen-Nurminen",
        c(0.1700, 0.8406), limits("mn"), 1e-4)
compare("ci_two_proportions", "Gart and Nam (1990), width, 7/25 vs 2/25",
        0.428, diff(ci_two_proportions(25, 25, 0.28, 0.08,
                                        method = "gn")[2:3]), 5e-4)
compare("ci_two_proportions", "stats::prop.test, Wald, with correction",
        prop.test(c(48, 24), c(80, 60))$conf.int,
        ci_two_proportions(80, 60, 0.6, 0.4, method = "wald_cc")[2:3], 1e-8)
limits <- function(m) ci_ratio_proportions(10, 20, 0.6, 0.3, method = m)[2:3]
compare("ci_ratio_proportions", "Gart and Nam (1988), logarithm + 1/2",
        c(0.88, 4.32), limits("log_half"), 0.006)
compare("ci_ratio_proportions", "Gart and Nam (1988), score",
        c(0.84, 4.59), limits("fm"), 0.006)
compare("ci_ratio_proportions", "Gart and Nam (1988), score with skewness",
        c(0.82, 4.95), limits("gn"), 0.006)
compare("ci_ratio_proportions", "Katz et al. (1978), lower limit", 0.97,
        ci_ratio_proportions(225, 111, 1.596078 * 0.153153, 0.153153,
                             conf_level = 0.975,
                             interval = "lower")[["lower"]], 0.005)
paired_width <- function(p11, p10, p01, n, m) {
  p1 <- p11 + p10
  p2 <- p11 + p01
  corr <- (p11 - p1 * p2) / sqrt(p1 * (1 - p1) * p2 * (1 - p2))
  diff(ci_paired_proportions(n, p1, p2, corr, method = m)[2:3])
}
compare("ci_paired_proportions", "Newcombe (1998), width", 0.273,
        paired_width(0.40, 0.24, 0.04, 50, "newcombe"), 0.0005)
compare("ci_paired_proportions", "Agresti and Min (2005), width", 0.22,
        paired_width(0.40, 8 / 86, 16 / 86, 86, "agresti_min"), 0.005)
compare("ci_paired_proportions", "Bonett and Price (2012), width", 0.163,
        paired_width(0.40, 0.25, 0.11, 200, "bonett_price"), 0.001)

# Confidence intervals: vaccine efficacy ---------------------------------------
compare("ss_ci_ve_cohort", "O'Neill (1988), n per group", 14224,
        ss_ci_ve_cohort(0.24, 0.8, 0.005)$n[1])
compare("ss_ci_ve_case_control", "O'Neill (1988), cases, 4 controls per case",
        280, ss_ci_ve_case_control(0.24, 0.8, 0.2, ratio = 4)$n[1], 1)
grid <- expand.grid(ve = c(0.5, 0.7, 0.9), width = c(0.1, 0.2),
                    p = c(0.02, 0.1, 0.3))
d <- with(grid, log((width + sqrt(width^2 + 4 * (1 - ve)^2)) /
                      (2 * (1 - ve))))
compare("ss_ci_ve_cohort",
        "World Health Organization (2021) formula, 18 designs",
        with(grid, ceiling((qnorm(0.975) / d)^2 *
                             ((1 + 1 / (1 - ve)) / p - 2))),
        mapply(function(w, ve, p) ss_ci_ve_cohort(w, ve, p)$n[1],
               grid$width, grid$ve, grid$p))
a <- with(grid, p * (1 - ve) / (1 - p * ve))
compare("ss_ci_ve_case_control",
        "World Health Organization (2021) formula, 18 designs, 2 controls",
        with(grid, ceiling((qnorm(0.975) / d)^2 *
                             (1 / (a * (1 - a)) + 1 / (2 * p * (1 - p))))),
        mapply(function(w, ve, p) {
          ss_ci_ve_case_control(w, ve, p, ratio = 2)$n[1]
        }, grid$width, grid$ve, grid$p))

# Confidence intervals: ROC curve and hazard rate ------------------------------
A <- 0.8
se <- sqrt((A * (1 - A) + 59 * (A / (2 - A) - A^2) +
              39 * (2 * A^2 / (1 + A) - A^2)) / (60 * 40))
compare("ci_auc", "Hanley and McNeil (1982) formula written out",
        A + c(-1, 1) * qnorm(0.975) * se, ci_auc(60, 40, A)[2:3], 1e-8)
compare("ss_ci_hazard", "Nelson (1982), events", 10,
        ss_ci_hazard(0.000069, 0.000164, conf_level = 0.9,
                     interval = "upper")$events)
compare("ci_hazard", "Chi-square limits written out",
        0.5 * qchisq(c(0.025, 0.975), 40) / 40, ci_hazard(20, 0.5)[2:3], 1e-8)

# Values read in the original publications (v0.6.1) ----------------------------
compare("ss_win_ratio", "O'Donnell (2023), WRestimates, total", 1376,
        ss_win_ratio(1.25, p_tie = 0.1)$n_total)
compare("ci_two_means", "Moore and McCabe (1999), unequal variances",
        c(1.2, 18.7),
        ci_two_means(21, 23, 11.01, 17.15, 51.48 - 41.52,
                     equal_var = FALSE)[2:3], 0.05)
compare("ci_one_proportion", "NIST handbook, 4 of 20, exact, 90%",
        c(0.071354, 0.401029),
        ci_one_proportion(20, 4 / 20, conf_level = 0.9)[2:3], 2e-6)
compare("ss_logrank",
        "Wu (2018, p. 77), 30% in control, same three formulas",
        c(626, 656, 698),
        vapply(c("freedman", "rubinstein", "schoenfeld"), function(m) {
          ss_logrank(hazard_rate(surv = 0.6, time = 3),
                     hazard_rate(surv = 0.5, time = 3), accrual = 5,
                     followup = 3, sides = 1, ratio = 3 / 7,
                     method = m)$n_total
        }, 0), 1)
compare("ss_logrank", "Lachin (2000, p. 413), hazards 0.18 and 0.15 vs 0.3",
        c(222, 128),
        vapply(c(0.18, 0.15), function(h) {
          ss_logrank(h, 0.3, accrual = 4, followup = 2, sides = 1)$n_total
        }, 0))
# Jung (2008), Table I: logrank test, all sizes
jung <- expand.grid(theta = c(0.3, 0.6, 0.9), followup = c(0, 2),
                    power = c(0.8, 0.9), hazard1 = c(0.35, 0.3))
compare("ss_paired_survival", "Jung (2008), Table I, 24 designs",
        c(78, 161, 259, 45, 95, 151, 105, 215, 347, 60, 127, 203,
          48, 87, 136, 28, 51, 79, 65, 117, 183, 38, 69, 106),
        mapply(function(h, theta, b, power) {
          ss_paired_survival(h, 0.5, theta, 3, b, power = power)$n_total
        }, jung$hazard1, jung$theta, jung$followup, jung$power), 1)
compare("ss_ci_ve_case_control", "O'Neill (1988, p. 1286), 1 control per case",
        336, ss_ci_ve_case_control(0.24, 0.8, 0.2)$n[1])

# Results file ---------------------------------------------------------------
names(rows) <- c("No.", "Function", "Source of the expected value",
                 "Expected", "clinss", "Largest difference", "Accepted",
                 "Result")
table_row <- function(x) paste0("| ", paste(x, collapse = " | "), " |")
writeLines(c(
  "# clinss validation results", "",
  "Written by `inst/validation/run-validation.R`. Do not edit by hand.", "",
  paste("* clinss version:", packageVersion("clinss")),
  paste("* R version:", getRversion()),
  paste("* mvtnorm version:", packageVersion("mvtnorm")),
  paste("* Platform:", R.version$platform),
  paste("* Date:", Sys.Date()),
  sprintf("* Comparisons passed: %d of %d", sum(rows$Result == "Pass"),
          nrow(rows)), "",
  table_row(names(rows)), table_row(rep("---", ncol(rows))),
  apply(rows, 1, function(r) table_row(trimws(r)))),
  "validation-results.md")
cat(sum(rows$Result == "Pass"), "of", nrow(rows), "comparisons passed.\n")
if (any(rows$Result == "FAIL")) print(rows[rows$Result == "FAIL", ])
