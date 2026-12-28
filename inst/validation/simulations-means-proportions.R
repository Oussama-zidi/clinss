# Monte Carlo checks of the designs for means, proportions and multi-arm
# multi-stage trials with a continuous outcome. Each design is simulated and
# analysed with the matching test. For each design the script prints the
# calculated and simulated power, and the simulated type I error at the limit
# of the null hypothesis. Run time: a few seconds.

library(clinss)
set.seed(2026)
reps <- 20000

show <- function(label, calculated, reject) {
  p <- mean(reject)
  cat(sprintf("%-46s calculated %.4f  simulated %.4f (SE %.4f)\n", label,
              calculated, p, sqrt(p * (1 - p) / length(reject))))
}

# Means and variances of `reps` samples of n normal observations.
samples <- function(n, mean, sd) {
  x <- matrix(rnorm(n * reps, mean, sd), nrow = reps)
  m <- rowMeans(x)
  list(mean = m, var = rowSums((x - m)^2) / (n - 1))
}

# Two means, t-test ----------------------------------------------------------
# t statistic for H0: mean1 - mean2 = null
two_t <- function(n1, n2, diff, sd, null) {
  a <- samples(n1, diff, sd)
  b <- samples(n2, 0, sd)
  v <- ((n1 - 1) * a$var + (n2 - 1) * b$var) / (n1 + n2 - 2)
  se <- sqrt(v * (1 / n1 + 1 / n2))
  (a$mean - b$mean - null) / se
}
r <- ss_two_means(5, 10, alpha = 0.05)
n <- r$n[[1]]
crit <- qt(0.975, 2 * n - 2)
show("Two means, superiority", r$power_achieved,
     abs(two_t(n, n, 5, 10, 0)) > crit)
show("  type I error", 0.05, abs(two_t(n, n, 0, 10, 0)) > crit)

r <- ss_two_means(0, 20, hypothesis = "noninferiority", margin = 10,
                  ratio = 2)
n <- r$n
crit <- qt(0.975, sum(n) - 2)
show("Two means, non-inferiority, ratio 2", r$power_achieved,
     two_t(n[1], n[2], 0, 20, -10) > crit)
show("  type I error", 0.025, two_t(n[1], n[2], -10, 20, -10) > crit)

r <- ss_two_means(1, 10, hypothesis = "equivalence", margin = 5,
                  alpha = 0.05, power = 0.8)
n <- r$n[[1]]
crit <- qt(0.95, 2 * n - 2)
equivalent <- function(diff) {
  a <- samples(n, diff, 10)
  b <- samples(n, 0, 10)
  se <- sqrt((a$var + b$var) / n)
  d <- a$mean - b$mean
  (d + 5) / se > crit & (d - 5) / se < -crit
}
show("Two means, equivalence", r$power_achieved, equivalent(1))
show("  type I error", 0.05, equivalent(5))

# One mean and paired means ----------------------------------------------------
one_t <- function(n, diff, sd) {
  a <- samples(n, diff, sd)
  a$mean / sqrt(a$var / n)
}
r <- ss_one_mean(5, 10, alpha = 0.05)
show("One mean, superiority", r$power_achieved,
     abs(one_t(r$n_total, 5, 10)) > qt(0.975, r$n_total - 1))

# pairs with correlation 0.5 and SD 10: the differences have SD 10
r <- ss_paired_means(4, 10, alpha = 0.05)
n <- r$n_total
person <- matrix(rnorm(n * reps, 0, sqrt(50)), nrow = reps)
d <- (person + rnorm(n * reps, 4, sqrt(50))) -
  (person + rnorm(n * reps, 0, sqrt(50)))
t <- rowMeans(d) / sqrt(rowSums((d - rowMeans(d))^2) / (n - 1) / n)
show("Paired means, superiority", r$power_achieved,
     abs(t) > qt(0.975, n - 1))

# Two proportions ----------------------------------------------------------------
r <- ss_two_proportions(0.6, 0.4, alpha = 0.05)
n <- r$n[[1]]
pooled_z <- function(p1, p2) {
  a <- rbinom(reps, n, p1) / n
  b <- rbinom(reps, n, p2) / n
  p <- (a + b) / 2
  (a - b) / sqrt(2 * p * (1 - p) / n)
}
show("Two proportions, superiority", r$power_achieved,
     abs(pooled_z(0.6, 0.4)) > qnorm(0.975))
show("  type I error", 0.05, abs(pooled_z(0.4, 0.4)) > qnorm(0.975))

# Farrington-Manning test: the variance at the margin is found once for each
# pair of counts
r <- ss_two_proportions(0.85, 0.85, hypothesis = "noninferiority",
                        margin = 0.1)
n <- r$n[[1]]
score_z <- function(p1, p2, margin) {
  counts <- data.frame(x = rbinom(reps, n, p1), y = rbinom(reps, n, p2))
  cells <- unique(counts)
  cells$z <- mapply(function(x, y) {
    p <- clinss:::fm_restricted_mle(x / n, y / n, n, n, -margin)
    (x / n - y / n + margin) / sqrt(sum(p * (1 - p)) / n)
  }, cells$x, cells$y)
  cells$z[match(paste(counts$x, counts$y), paste(cells$x, cells$y))]
}
show("Two proportions, non-inferiority", r$power_achieved,
     score_z(0.85, 0.85, 0.1) > qnorm(0.975))
show("  type I error", 0.025, score_z(0.75, 0.85, 0.1) > qnorm(0.975))

# One proportion, exact test -----------------------------------------------------
r <- ss_one_proportion(0.35, 0.20, power = 0.8, alpha = 0.05, sides = 1)
n <- r$n_total
p_value <- function(x) pbinom(x - 1, n, 0.20, lower.tail = FALSE)
show("One proportion, exact test", r$power_achieved,
     p_value(rbinom(reps, n, 0.35)) <= 0.05)
show("  type I error (at most 0.05)", 0.05,
     p_value(rbinom(reps, n, 0.20)) <= 0.05)

# Multi-arm multi-stage, continuous outcome --------------------------------------
# Least favourable configuration: one treatment with effect 0.545, the others
# with 0.178, standard deviation 1. A treatment is dropped when its statistic
# falls below the futility limit. The trial stops when a statistic exceeds
# the efficacy limit and the largest one is selected.
trial <- function(r, effects) {
  n <- r$n[["control"]]
  J <- r$parameters$stages
  k <- length(effects)
  limits <- r$tables$boundaries
  if (is.null(limits)) {
    limits <- data.frame(lower = r$parameters$c_alpha,
                         upper = r$parameters$c_alpha)
  }
  runs <- 2 * reps
  sums <- matrix(0, runs, k + 1)
  active <- matrix(TRUE, runs, k)
  selected <- rep(0, runs)
  for (j in seq_len(J)) {
    m <- n / J
    for (arm in 1:(k + 1)) {
      sums[, arm] <- sums[, arm] +
        rnorm(runs, m * c(effects, 0)[arm], sqrt(m))
    }
    z <- (sums[, 1:k] - sums[, k + 1]) / sqrt(2 * j * m)
    z[!active] <- -Inf
    best <- max.col(z)
    largest <- z[cbind(seq_len(runs), best)]
    stop_now <- selected == 0 & largest > limits$upper[j]
    selected[stop_now] <- best[stop_now]
    active <- active & z > limits$lower[j]
  }
  selected
}
for (stages in 1:3) {
  r <- ss_mams_means(0.545, 0.178, 3, power = 0.9, stages = stages)
  show(sprintf("Multi-arm, 3 treatments, %d stage(s)", stages),
       r$power_achieved, trial(r, c(0.545, 0.178, 0.178)) == 1)
  show("  familywise error", 0.05, trial(r, c(0, 0, 0)) > 0)
}
