# Monte Carlo checks of the confidence interval procedures.
# Each trial is simulated at the calculated sample size. The table shows the
# coverage of the interval (nominal 0.95) and the ratio of the average width
# to the target width, which should be close to or just below 1.
# Run time: about one minute.

library(clinss)
set.seed(2026)
reps <- 4000

show <- function(label, r, truth, one_trial) {
  ci <- replicate(reps, one_trial(r$n))
  inside <- ci["lower", ] <= truth & truth <= ci["upper", ]
  cat(sprintf("%-40s n %5d  coverage %.3f  width ratio %.3f\n", label,
              r$n_total, mean(inside),
              mean(ci["upper", ] - ci["lower", ]) / r$width_target))
}

show("One mean", ss_ci_one_mean(10, 28), 50, function(n) {
  x <- rnorm(n, 50, 28)
  ci_one_mean(n, sd(x), mean(x))
})
show("Two means, Welch", ss_ci_two_means(20, 32, 38, equal_var = FALSE), 0,
     function(n) {
  x <- rnorm(n[1], 0, 32); y <- rnorm(n[2], 0, 38)
  ci_two_means(n[1], n[2], sd(x), sd(y), mean(x) - mean(y),
               equal_var = FALSE)
})
size <- c(1400, 1800, 600)
population <- lapply(1:3, function(h) rnorm(size[h], 10 * h, 5 * h))
r <- ss_ci_stratified_mean(2, size, vapply(population, sd, 0))
show("Stratified mean", r, mean(unlist(population)), function(n) {
  n <- r$tables$strata$n
  x <- lapply(1:3, function(h) sample(population[[h]], n[h]))
  ci_stratified_mean(n, size, vapply(x, sd, 0), vapply(x, mean, 0))
})
for (m in c("exact", "wilson", "wald")) {
  show(paste("One proportion,", m), ss_ci_one_proportion(0.1, 0.2, method = m),
       0.2, function(n) ci_one_proportion(n, rbinom(1, n, 0.2) / n,
                                          method = m))
}
for (m in c("newcombe", "mn", "fm", "gn", "wald")) {
  show(paste("Difference of proportions,", m),
       ss_ci_two_proportions(0.25, 0.3, 0.15, method = m), 0.15, function(n) {
    ci_two_proportions(n[1], n[2], rbinom(1, n[1], 0.3) / n[1],
                       rbinom(1, n[2], 0.15) / n[2], method = m)
  })
}
for (m in c("log", "log_half", "mn", "fm", "gn")) {
  show(paste("Vaccine efficacy, cohort,", m),
       ss_ci_ve_cohort(0.2, 0.7, 0.05, method = m), 0.7, function(n) {
    p1 <- rbinom(1, n[1], 0.015) / n[1]
    p2 <- rbinom(1, n[2], 0.05) / n[2]
    ci_ve_cohort(n[1], n[2], 1 - p1 / p2, p2, method = m)
  })
}
coverage_cases <- 0.5 * 0.3 / (1 - 0.5 * 0.7)
for (m in c("log", "log_half", "mn", "fm")) {
  show(paste("Vaccine efficacy, case-control,", m),
       ss_ci_ve_case_control(0.2, 0.7, 0.5, ratio = 2, method = m), 0.7,
       function(n) {
    p1 <- rbinom(1, n[1], coverage_cases) / n[1]
    p2 <- rbinom(1, n[2], 0.5) / n[2]
    ci_ve_case_control(n[1], n[2], 1 - p1 * (1 - p2) / (p2 * (1 - p1)), p2,
                       method = m)
  })
}
cells <- c(0.40, 0.20, 0.10, 0.30)          # both, first only, second only, none
corr <- (0.40 - 0.6 * 0.5) / sqrt(0.6 * 0.4 * 0.5 * 0.5)
for (m in c("newcombe", "agresti_min", "bonett_price")) {
  show(paste("Paired proportions,", m),
       ss_ci_paired_proportions(0.15, 0.6, 0.5, corr, method = m), 0.10,
       function(n) {
    x <- rmultinom(1, n, cells) / n
    p1 <- x[1] + x[2]; p2 <- x[1] + x[3]
    ci_paired_proportions(n, p1, p2, (x[1] - p1 * p2) /
                            sqrt(p1 * (1 - p1) * p2 * (1 - p2)), method = m)
  })
}
shift <- qnorm(0.8) * sqrt(2)
show("Area under the ROC curve", ss_ci_auc(0.10, 0.8), 0.8, function(n) {
  x <- rnorm(n[1], shift); y <- rnorm(n[2])
  auc <- (sum(rank(c(x, y))[seq_along(x)]) - n[1] * (n[1] + 1) / 2) /
    (n[1] * n[2])
  ci_auc(n[1], n[2], auc)
})
r <- ss_ci_hazard(0.4, 1)
show("Hazard rate, fixed number of events", r, 1, function(n) {
  ci_hazard(r$events, r$events / sum(rexp(n, 1)))
})
