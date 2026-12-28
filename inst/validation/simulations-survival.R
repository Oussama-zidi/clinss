# Monte Carlo checks of the survival procedures.
# Each design is simulated from raw data and analysed with the matching test.
# The formulas are large-sample approximations: with fewer than about 100
# participants the simulated power can differ by a few points, and it gets
# closer as the design grows (see the two paired designs). Run time: about
# one minute.

library(clinss)
set.seed(2026)

# Uniform entry over the accrual period, exponential loss, end of trial.
censoring <- function(n, accrual, followup, loss = 0) {
  admin <- followup + runif(n, 0, accrual)
  if (loss == 0) admin else pmin(admin, rexp(n, -log(1 - loss)))
}

# Logrank statistic for H0: hazard ratio (group 1 / group 2) = margin.
logrank_z <- function(time, event, group1, margin = 1) {
  o <- order(time)
  event <- event[o]; group1 <- group1[o]
  n <- length(time)
  risk1 <- rev(cumsum(rev(group1)))
  risk2 <- rev(cumsum(rev(!group1)))
  p <- margin * risk1 / (margin * risk1 + risk2)
  sum((group1 - p)[event]) / sqrt(sum((p * (1 - p))[event]))
}

show <- function(label, calculated, reject) {
  p <- mean(reject)
  cat(sprintf("%-46s calculated %.4f  simulated %.4f (SE %.4f)\n", label,
              calculated, p, sqrt(p * (1 - p) / length(reject))))
}

reps <- 10000

# One hazard rate -----------------------------------------------------------
r <- ss_one_hazard(0.462, 0.693, accrual = 1.28, followup = 1, alpha = 0.1,
                   sides = 1)
z <- replicate(reps, {
  t <- rexp(r$n_total, 0.462)
  cc <- censoring(r$n_total, 1.28, 1)
  d <- sum(t <= cc)
  sqrt(d) * log(d / sum(pmin(t, cc)) / 0.693)
})
show("One hazard rate, one-sided 0.10", r$power_achieved, z < -qnorm(0.9))

# Logrank, proportional hazards ---------------------------------------------
sim_two <- function(n1, n2, t1, t2, accrual, followup, loss1 = 0, loss2 = 0,
                    margin = 1) {
  cc <- c(censoring(n1, accrual, followup, loss1),
          censoring(n2, accrual, followup, loss2))
  t <- c(t1, t2)
  logrank_z(pmin(t, cc), t <= cc, rep(c(TRUE, FALSE), c(n1, n2)), margin)
}
h1 <- hazard_rate(surv = 0.7, time = 2)
h2 <- hazard_rate(surv = 0.5, time = 2)
for (m in c("schoenfeld", "freedman", "rubinstein")) {
  r <- ss_logrank(h1, h2, accrual = 2, followup = 2, method = m)
  z <- replicate(reps, sim_two(r$n[1], r$n[2], rexp(r$n[1], h1),
                               rexp(r$n[2], h2), 2, 2))
  show(paste("Logrank,", m), r$power_achieved, abs(z) > qnorm(0.975))
}
r <- ss_logrank_lachin(0.2, 0.3, accrual = 3, followup = 2, loss1 = 0.05,
                       loss2 = 0.05)
z <- replicate(reps, sim_two(r$n[1], r$n[2], rexp(r$n[1], 0.2),
                             rexp(r$n[2], 0.3), 3, 2, 0.05, 0.05))
show("Logrank, Lachin-Foulkes with losses", r$power_achieved,
     abs(z) > qnorm(0.975))

# Logrank, delayed treatment effect (Lakatos) -------------------------------
r <- ss_logrank_lakatos(hazard1 = c(0.4, 0.2), hazard2 = 0.4, accrual = 1,
                        followup = 3, loss1 = 0.05, loss2 = 0.05)
delayed <- function(n) {            # hazard 0.4 during year 1, then 0.2
  e <- rexp(n)
  ifelse(e < 0.4, e / 0.4, 1 + (e - 0.4) / 0.2)
}
z <- replicate(reps, sim_two(r$n[1], r$n[2], delayed(r$n[1]),
                             rexp(r$n[2], 0.4), 1, 3, 0.05, 0.05))
show("Logrank, delayed effect (Lakatos)", r$power_achieved,
     abs(z) > qnorm(0.975))

# Non-inferiority logrank ---------------------------------------------------
r <- ss_logrank_ni(margin = 1.5, hazard2 = 0.3, accrual = 2, followup = 3)
z <- replicate(reps, sim_two(r$n[1], r$n[2], rexp(r$n[1], 0.3),
                             rexp(r$n[2], 0.3), 2, 3, margin = 1.5))
show("Non-inferiority logrank, power", r$power_achieved, z < -qnorm(0.975))
z <- replicate(reps, sim_two(r$n[1], r$n[2], rexp(r$n[1], 0.45),
                             rexp(r$n[2], 0.3), 2, 3, margin = 1.5))
show("Non-inferiority logrank, type I error", 0.025, z < -qnorm(0.975))

# Paired survival times -----------------------------------------------------
# Positive stable frailty (Chambers, Mallows and Stuck 1976).
paired_times <- function(n, h1, h2, theta) {
  u <- runif(n, 0, pi)
  w <- rexp(n)
  frailty <- sin(theta * u) / sin(u)^(1 / theta) *
    (sin((1 - theta) * u) / w)^((1 - theta) / theta)
  cbind((rexp(n) / frailty)^theta / h1, (rexp(n) / frailty)^theta / h2)
}
cat(sprintf("Correlation, theta = 0.5: formula %.3f, simulated %.3f\n",
            frailty_correlation(0.5),
            cor(paired_times(2e5, 1, 1, 0.5))[1, 2]))

# Standardised paired statistics, with the variance estimated from the
# contribution of each pair.
paired_z <- function(t1, t2, cc, test, admin) {
  n <- length(cc)
  x1 <- pmin(t1, cc); x2 <- pmin(t2, cc)
  times <- sort(unique(c(x1[t1 <= cc], x2[t2 <= cc])))
  risk <- function(x) n - findInterval(times, sort(x), left.open = TRUE)
  y1 <- risk(x1); y2 <- risk(x2)
  d1 <- tabulate(match(x1[t1 <= cc], times), length(times))
  d2 <- tabulate(match(x2[t2 <= cc], times), length(times))
  ok <- y1 > 0 & y2 > 0
  if (test == "logrank") {
    k1 <- ifelse(ok, y2 / (y1 + y2), 0)
    k2 <- ifelse(ok, y1 / (y1 + y2), 0)
  } else {
    s1 <- cumprod(1 - ifelse(y1 > 0, d1 / y1, 0))
    s2 <- cumprod(1 - ifelse(y2 > 0, d2 / y2, 0))
    grid <- c(times, max(cc))
    # integral of the weight between successive times
    step <- vapply(seq_along(times), function(i) {
      m <- (grid[i] + grid[i + 1]) / 2
      (grid[i + 1] - grid[i]) * admin(m)
    }, 0)
    k1 <- ifelse(y1 > 0, rev(cumsum(rev(s1 * step))) * n / y1, 0)
    k2 <- ifelse(y2 > 0, rev(cumsum(rev(s2 * step))) * n / y2, 0)
  }
  martingale <- function(x, event, k, d, y) {
    h <- cumsum(k * ifelse(y > 0, d / y, 0))
    jump <- numeric(n)
    jump[event] <- k[match(x[event], times)]
    jump - c(0, h)[findInterval(x, times) + 1]
  }
  e <- martingale(x1, t1 <= cc, k1, d1, y1) -
    martingale(x2, t2 <= cc, k2, d2, y2)
  if (test == "logrank") {
    total <- sum(k1 * d1) - sum(k2 * d2)
    total / sqrt(sum(e^2))
  } else {
    sum((s1 - s2) * step) * n / sqrt(sum(e^2))
  }
}
for (h2 in c(0.5, 0.35)) for (test in c("logrank", "km")) {
  r <- ss_paired_survival(0.3, h2, theta = 0.6, accrual = 3, followup = 2,
                          loss = 0.05, test = test)
  n <- r$n_total
  z <- replicate(reps / 2, {
    t <- paired_times(n, 0.3, h2, 0.6)
    paired_z(t[, 1], t[, 2], censoring(n, 3, 2, 0.05), test,
             function(s) pmin(1, pmax(0, (5 - s) / 3)))
  })
  show(sprintf("Paired survival, %s, %d pairs", test, n), r$power_achieved,
       abs(z) > qnorm(0.975))
}

# Win ratio -----------------------------------------------------------------
# One ordered endpoint with 10 levels, which gives ties.
draw <- function(n, shift) pmin(9, floor(10 * plogis(rlogis(n) + shift)))
win_loss <- function(a, b) {
  f <- tabulate(b + 1, 10)
  below <- cumsum(c(0, f))[a + 1]
  tie <- f[a + 1]
  c(sum(below), sum(length(b) - below - tie), sum(tie))
}
big <- win_loss(draw(1e6, 0.4), draw(1e6, 0))
wr <- big[1] / big[2]
p_tie <- big[3] / sum(big)
r <- ss_win_ratio(win_ratio = wr, p_tie = p_tie)
z <- replicate(reps, {
  w <- win_loss(draw(r$n[1], 0.4), draw(r$n[2], 0))
  tie <- w[3] / sum(w)
  log(w[1] / w[2]) / sqrt(16 * (1 + tie) / (3 * (1 - tie)) / r$n_total)
})
show("Win ratio", r$power_achieved, abs(z) > qnorm(0.975))
