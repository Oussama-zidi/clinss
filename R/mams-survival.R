# mams-survival.R
# Multi-arm multi-stage (MAMS) design for a time-to-event outcome. Several
# experimental arms are compared with a common control. At each interim
# analysis an arm is dropped for lack of benefit when its estimated hazard
# ratio versus control is not below a critical value; optional efficacy
# boundaries can also be used. Interim analyses may use an intermediate
# outcome (I) and the final analysis a definitive outcome (D). Each analysis
# is triggered by a target number of control-arm events.
#
# Methods: Royston, Parmar and Qian (2003); Royston, Barthel, Parmar,
# Choodari-Oskooei and Isham (2011); Barthel, Royston and Parmar (2009);
# Bratton, Choodari-Oskooei and Royston (2015); Blenkinsop and
# Choodari-Oskooei (2019).
#
# Licence notice
# --------------
# This file is derived from the Stata program nstage, version 5.0.0
# (04 Oct 2021), by Patrick Royston, Daniel J. Bratton, Babak
# Choodari-Oskooei, Alexandra Blenkinsop and Friederike M.-S. Barthel
# (MRC Clinical Trials Unit at UCL), which is distributed under the GNU
# General Public License version 3. It was translated to R and modified for
# the clinss package in 2026. This file is distributed under the GNU General
# Public License version 3 (see the LICENSE file of the package).
#
# Modifications with respect to the original program:
#   * rewritten as R functions; Stata display code replaced by the
#     clinss_result print(), summary(), as.data.frame() and report() methods;
#   * arguments renamed to clinss conventions;
#   * the event search now adds events until the stage power reaches its
#     target for both directions of effect (hr1 < hr0 and hr1 > hr0);
#   * arms that stop for efficacy are counted once (not twice) in the
#     probabilities of k arms passing each stage;
#   * the efficacy critical hazard ratio is computed from the null hazard
#     ratio, consistent with the efficacy rule used in the simulation;
#   * the simcorr() and noiterate options and the menu interface are not
#     included.

REF_MAMS_SURVIVAL <- paste0(
  "Royston P, Barthel FM-S, Parmar MKB, Choodari-Oskooei B, Isham V (2011). ",
  "Designs for clinical trials with time-to-event outcomes based on ",
  "stopping guidelines for lack of benefit. Trials 12:81. ",
  "doi:10.1186/1745-6215-12-81. Bratton DJ, Choodari-Oskooei B, Royston P ",
  "(2015). Stata Journal 15:350-368. Blenkinsop A, Choodari-Oskooei B ",
  "(2019). Stata Journal 19:782-802.")

# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------

# Rounding with halves away from zero (the convention of the original
# program), used for cumulative patient numbers.
tte_round <- function(x) {
  r <- sign(x) * floor(abs(x) + 0.5)
  r[!is.na(r) & r == 0] <- 0
  r
}

tte_reldif <- function(x, y) abs(x - y) / (abs(y) + 1)

# Probability of an event by time t under an exponential distribution.
tte_cdf <- function(t, h) 1 - exp(-h * t)

# P(Z_1 <= u_1, ..., Z_k <= u_k) for a standard multivariate normal vector
# with correlation matrix R (Genz-Bretz algorithm, package mvtnorm).
tte_pmvn <- function(upper, R) {
  upper <- as.numeric(upper)
  R <- as.matrix(R)
  if (length(upper) == 1L) return(stats::pnorm(upper / sqrt(R[1, 1])))
  as.numeric(mvtnorm::pmvnorm(
    lower = rep(-Inf, length(upper)), upper = upper, corr = R,
    algorithm = mvtnorm::GenzBretz(maxpts = 1e6, abseps = 1e-6, releps = 0)))
}

# Matrix square root B of a correlation matrix S, with S = B %*% t(B).
tte_mat_sqrt <- function(S) {
  e <- eigen(S, symmetric = TRUE)
  if (min(e$values) < -1e-8) {
    stop("The between-stage correlation matrix is not positive ",
         "semi-definite.", call. = FALSE)
  }
  e$vectors %*% diag(sqrt(pmax(e$values, 0)), nrow = nrow(S))
}

# ---------------------------------------------------------------------------
# Accrual and event model
# ---------------------------------------------------------------------------

# Expected number of events by the last of `times`, for uniform accrual at
# rate accrual[j] during period j (from times[j - 1] to times[j]) and
# exponential survival with hazard `haz`. Accrual stops at `accrual_stop`
# when it is given. Also returns the number of patients still at risk.
tte_events_by_time <- function(accrual, times, haz, accrual_stop = NULL) {
  ns <- length(times)
  if (!is.null(accrual_stop) && accrual_stop >= times[ns]) accrual_stop <- NULL
  tt <- c(0, times)
  a <- -1
  dstop <- 0
  if (!is.null(accrual_stop)) {
    for (j in seq_len(ns)) {
      if (accrual_stop > tt[j] && accrual_stop <= tt[j + 1]) {
        if (tte_reldif(accrual_stop, tt[j + 1]) < 1e-5) {
          a <- j
          dstop <- 0
        } else {
          a <- j - 1
          dstop <- accrual_stop - tt[a + 1]
        }
      }
    }
  }

  # accrual stops during the first period
  if (a == 0) {
    Fs <- tte_cdf(dstop, haz)
    f <- accrual_stop - Fs / haz
    n_at_risk <- accrual[1] * (accrual_stop - f)
    e_stop <- accrual[1] * f
    return(list(e = e_stop + n_at_risk * tte_cdf(times[ns] - accrual_stop, haz),
                atrisk = n_at_risk))
  }

  n_prev <- 0
  e_prev <- 0
  e_j <- 0
  for (j in seq_len(ns)) {
    dj <- tt[j + 1] - tt[j]
    Fj <- tte_cdf(dj, haz)
    f <- dj - Fj / haz
    n_j <- (1 - Fj) * n_prev + accrual[j] * (dj - f)
    e_j <- e_prev + accrual[j] * f + n_prev * Fj
    if (j == a) {
      # accrual stops during period j + 1 (or exactly at the end of period j)
      if (dstop > 0) {
        Fs <- tte_cdf(dstop, haz)
        f <- dstop - Fs / haz
        n_stop <- n_j * (1 - Fs) + accrual[j + 1] * (dstop - f)
        e_stop <- e_j + accrual[j + 1] * f + n_j * Fs
      } else {
        n_stop <- n_j
        e_stop <- e_j
      }
      e_j <- e_stop + n_stop * tte_cdf(times[ns] - accrual_stop, haz)
      n_prev <- n_stop
      break
    }
    n_prev <- n_j
    e_prev <- e_j
  }
  list(e = e_j, atrisk = n_prev)
}

# Stage end times at which the target cumulative numbers of control-arm
# events are expected (Newton-Raphson). hazard = c(I-outcome, D-outcome).
tte_time_to_events <- function(accrual, events, hazard, accrual_stop = 0,
                               tol = 1e-4) {
  ns <- length(events)
  h1 <- hazard[1]
  med1 <- log(2) / h1
  if (ns > 1) {
    h2 <- hazard[2]
    med2 <- log(2) / h2
  }
  tv <- rep(NA_real_, ns)
  infeasible <- function(m) {
    stop("Design is infeasible: too few patients to observe ", events[m],
         " events in stage ", m, ".", call. = FALSE)
  }

  # stage 1
  g <- events[1]
  t1 <- med1
  i <- 0
  while (abs(g) > tol && i < 100) {
    if (accrual_stop == 0 || accrual_stop >= t1) {
      g <- events[1] - tte_events_by_time(accrual[1], t1, h1)$e
      gp <- -accrual[1] * tte_cdf(t1, h1)
    } else {
      g <- events[1] - tte_events_by_time(accrual[1], t1, h1, accrual_stop)$e
      n_stop <- accrual[1] * tte_cdf(accrual_stop, h1) / h1
      gp <- -n_stop * h1 * (1 - tte_cdf(t1 - accrual_stop, h1))
    }
    if (abs(gp) < 1e-10) infeasible(1)
    t1 <- t1 - g / gp
    i <- i + 1
  }
  tv[1] <- t1
  if (ns > 1 && accrual_stop > 0 && accrual_stop < t1) {
    stop("Design is infeasible: accrual stops during stage 1.", call. = FALSE)
  }
  enough <- FALSE
  e_prev_stage <- NA_real_
  if (ns == 1) return(list(t = tv, enough = enough, ev21 = e_prev_stage))

  # stages 2 to ns
  for (m in 2:ns) {
    acc_prev <- accrual[1:(m - 1)]
    t_prev <- tv[1:(m - 1)]
    tm1 <- tv[m - 1]
    h <- if (m < ns) h1 else h2
    e_prev_stage <- tte_events_by_time(acc_prev, t_prev, h)$e
    # the previous stage already provides enough events: zero-length stage
    if (e_prev_stage >= events[m]) {
      tv[m] <- tm1
      if (m < ns) next
      enough <- TRUE
      break
    }
    g <- events[m]
    tm <- tm1 + 0.5 * (if (m < ns) med1 else med2)
    i <- 0
    while (abs(g) > tol && i < 500) {
      dt <- tm - tm1
      if (dt <= 0) {
        tm <- 1.001 * tm1
        dt <- tm - tm1
      }
      if (m < ns || accrual_stop == 0 || accrual_stop >= tm) {
        r <- tte_events_by_time(c(acc_prev, accrual[m]), c(t_prev, tm), h)
        g <- events[m] - r$e
        Fd <- tte_cdf(dt, h)
        gp <- -accrual[m] * Fd - r$atrisk * h * (1 - Fd)
      } else {
        r <- tte_events_by_time(c(acc_prev, accrual[m]), c(t_prev, tm), h,
                                accrual_stop)
        g <- events[m] - r$e
        gp <- -r$atrisk * h * (1 - tte_cdf(tm - accrual_stop, h))
      }
      if (abs(gp) < 1e-10) infeasible(m)
      tm <- tm - g / gp
      i <- i + 1
    }
    tv[m] <- tm
    if (m < ns && accrual_stop > 0 && accrual_stop < tm) {
      stop("Design is infeasible: accrual stops during stage ", m,
           ", before the final stage.", call. = FALSE)
    }
  }
  list(t = tv, enough = enough, ev21 = e_prev_stage)
}

# ---------------------------------------------------------------------------
# Stage-wise design: events, critical hazard ratios, times, patients
# ---------------------------------------------------------------------------

# For each stage, find the smallest number of control-arm events giving the
# stage power, then the stage end time and cumulative patients.
# classic = TRUE uses the null variance (1 + 1/ratio) / e for the critical
# hazard ratio (Royston et al. 2011; Bratton et al. 2015). classic = FALSE
# uses 1/e + 1/e*, the updated algorithm, which gives slightly larger
# designs with more accurate error rates.
tte_stage_design <- function(J, accrual, alpha, arms, hr0, hr1, power, ratio,
                             surv_time, surv_prob, accrual_stop, classic) {
  hr0S <- rep(hr0[1], J)
  hr1S <- rep(hr1[1], J)
  hazard <- rep(-log(surv_prob[1]) / surv_time[1], J)
  if (J > 1) {
    hr0S[J] <- hr0[2]
    hr1S[J] <- hr1[2]
    hazard[J] <- -log(surv_prob[2]) / surv_time[2]
  }
  sgn <- ifelse(hr1S > hr0S, -1, 1)
  have_D <- tte_reldif(hazard[1], hazard[J]) > 1e-4
  acc0S <- accrual / (1 + ratio * (arms - 1))     # control-arm accrual rates
  acc1S <- ratio * acc0S                          # per experimental arm
  fac <- 1 + 1 / ratio
  zalphaS <- stats::qnorm(alpha)
  zomegaS <- stats::qnorm(power)
  omegaS <- power
  haz1S <- hazard * hr1S
  ts_arg <- if (accrual_stop > 0) accrual_stop else NULL
  eS <- eSstar <- lndelS <- tS <- rep(NA_real_, J)
  notes <- character(0)

  se_fun <- function(e, es) sqrt(1 / e + 1 / es)
  e_start <- function(i) {
    trunc(1 + fac * ((zomegaS[i] - zalphaS[i]) /
                       (log(hr0S[i]) - log(hr1S[i])))^2)
  }

  # Stage m evaluated at e control-arm events: critical log hazard ratio,
  # stage end times, events per experimental arm and the power z-value.
  # `enough` is TRUE when the previous stage already provides e events.
  eval_stage <- function(m, e) {
    ev <- c(eS[seq_len(m - 1)], e)
    lndel <- log(hr0S[m]) + sgn[m] * zalphaS[m] * sqrt(fac / e)
    if (m == 1) {
      tt <- list(t = tte_time_to_events(acc0S[1], e, hazard[1],
                                        accrual_stop)$t[1], enough = FALSE)
    } else {
      tt <- tte_time_to_events(acc0S[1:m], ev, c(hazard[1], hazard[m]),
                               accrual_stop)
    }
    if (tt$enough) {
      e <- tt$ev21
      es <- trunc(1 + ratio * e)
    } else {
      es <- trunc(1 + tte_events_by_time(acc1S[1:m], tt$t[1:m], haz1S[m],
                                         ts_arg)$e)
      if (!classic) {
        lndel <- log(hr0S[m]) + sgn[m] * zalphaS[m] * se_fun(e, es)
      }
    }
    zm <- sgn[m] * (lndel - log(hr1S[m])) / se_fun(e, es)
    list(e = e, es = es, lndel = lndel, t = tt$t, zm = zm, enough = tt$enough)
  }

  # Smallest number of control-arm events reaching the stage power. When the
  # starting value is below target (always the case when hr1 < hr0), events
  # are added one at a time; otherwise they are removed while the target is
  # still reached (this can happen when hr1 > hr0).
  search_stage <- function(m) {
    r <- eval_stage(m, e_start(m))
    if (r$enough) return(r)
    iter <- 0
    if (r$zm >= zomegaS[m]) {
      while (r$e > 1) {
        r_less <- eval_stage(m, r$e - 1)
        if (r_less$enough || r_less$zm < zomegaS[m]) break
        r <- r_less
      }
      return(r)
    }
    while (r$zm < zomegaS[m] && !r$enough) {
      iter <- iter + 1
      if (iter > 1e5) {
        stop("Stage ", m, ": the event search did not converge.", call. = FALSE)
      }
      r <- eval_stage(m, r$e + 1)
    }
    r
  }

  for (m in seq_len(J)) {
    r <- search_stage(m)
    if (r$enough) {
      notes <- c(notes, sprintf(paste0(
        "Stage %d already provides %d events, more than enough for stage ",
        "%d; stage %d has zero length and its power rises from %.3f to ",
        "%.3f."), m - 1, as.integer(tte_round(r$e)), m, m, omegaS[m],
        stats::pnorm(r$zm)))
    }
    eS[m] <- r$e
    eSstar[m] <- r$es
    lndelS[m] <- r$lndel
    tS[1:m] <- r$t[1:m]
    omegaS[m] <- stats::pnorm(r$zm)
    zomegaS[m] <- r$zm

    if (m == 1) {
      n1 <- if (accrual_stop > 0) acc0S[1] * min(accrual_stop, tS[1]) else
        acc0S[1] * tS[1]
      if (n1 < eS[1]) {
        stop("Design is infeasible: the accrual period is too short.",
             call. = FALSE)
      }
    }
  }
  etot1 <- eS[1] + (arms[1] - 1) * eSstar[1]

  out <- list(J = J, arms = arms, accrual = accrual, acc0S = acc0S,
              hr0S = hr0S, hr1S = hr1S, alphaS = alpha, zalphaS = zalphaS,
              median1 = log(2) / hazard[1], medianJ = log(2) / hazard[J],
              have_D = have_D, ratio = ratio, fac = fac, sgn = sgn,
              omegaS = omegaS, zomegaS = zomegaS, eS = eS, eSstar = eSstar,
              lndelS = lndelS, tS = tS, notes = notes)

  if (J == 1) {
    nS <- tte_round(n1)
    nexpS <- tte_round(nS * (arms[1] - 1) * ratio)
    return(c(out, list(nS = nS, nexpS = nexpS, ntotS = nS + nexpS,
                       etotS = etot1, eexpS = etot1 - eS[1])))
  }

  # cumulative patients, using the time actually spent accruing in each stage
  tSt <- c(tS[1], diff(tS))
  if (accrual_stop > 0) {
    if (accrual_stop < tS[1]) tSt[1] <- accrual_stop
    for (i in 2:J) {
      if (accrual_stop < tS[i]) tSt[i] <- max(0, accrual_stop - tS[i - 1])
    }
  }
  nS <- nexpS <- numeric(J)
  nS[1] <- acc0S[1] * tSt[1]
  nexpS[1] <- ratio * (arms[1] - 1) * acc0S[1] * tSt[1]
  for (i in 2:J) {
    nS[i] <- nS[i - 1] + acc0S[i] * tSt[i]
    if (nS[i] < eS[i]) {
      stop("Design is infeasible: fewer control patients (", round(nS[i]),
           ") than control events (", eS[i], ") in stage ", i, ".",
           call. = FALSE)
    }
    nexpS[i] <- nexpS[i - 1] + ratio * (arms[i] - 1) * acc0S[i] * tSt[i]
  }
  nS <- tte_round(nS)
  nexpS <- tte_round(nexpS)
  eexpS <- c(etot1 - eS[1], (arms[-1] - 1) * eSstar[-1])
  etotS <- eS + eexpS

  c(out, list(nS = nS, nexpS = nexpS, ntotS = nS + nexpS, etotS = etotS,
              eexpS = eexpS))
}

# Correlation between the stage-wise test statistics of one arm
# (Royston et al. 2011): sqrt(e_i / e_j), attenuated by c_att for the final
# stage when the I and D outcomes differ. Also returns the pairwise error
# rate and pairwise power as multivariate normal probabilities.
tte_stage_corr <- function(des, c_att) {
  eS <- des$eS
  J <- length(eS)
  R <- diag(J)
  for (i in 1:(J - 1)) {
    for (j in (i + 1):J) {
      r <- min(sqrt(eS[i] / eS[j]), 1)
      if (des$have_D && j == J) r <- r * c_att
      R[i, j] <- R[j, i] <- r
    }
  }
  if (min(eigen(R, symmetric = TRUE, only.values = TRUE)$values) < -1e-8) {
    stop("The between-stage correlation matrix is not positive definite ",
         "(entries for the final stage are multiplied by 1.1 * corr when the ",
         "I and D outcomes differ). Try a smaller `corr`.", call. = FALSE)
  }
  list(R = R, pw_alpha = tte_pmvn(des$zalphaS, R),
       pw_power = tte_pmvn(des$zomegaS, R))
}

# Nominal p-value boundaries for efficacy at stages 1 to J - 1.
tte_efficacy_bounds <- function(type, p, J, alpha_final, info_time) {
  E <- rep(NA_real_, J)
  if (type == "hp") {
    E[] <- if (length(p)) p[1] else 0.0005
  } else if (type == "obf") {
    E <- 2 * (1 - stats::pnorm(stats::qnorm(1 - alpha_final / 2) /
                                 sqrt(info_time)))
    if (any(round(E[-J], 3) > round(alpha_final, 3))) {
      warning("An O'Brien-Fleming type efficacy boundary is larger than the ",
              "final-stage significance level.", call. = FALSE)
    }
  } else {
    if (length(p) != J - 1) {
      stop("`efficacy_p` must give one p-value for each of the first ",
           J - 1, " stages.", call. = FALSE)
    }
    E[1:(J - 1)] <- p
  }
  if (J > 2 && any(diff(E[1:(J - 1)]) < 0)) {
    stop("Efficacy p-value boundaries must be non-decreasing over stages.",
         call. = FALSE)
  }
  E[J] <- NA_real_
  E
}

# ---------------------------------------------------------------------------
# Simulation of error rates under the global null hypothesis
# ---------------------------------------------------------------------------

# Simulates the K x J test statistics under the global null hypothesis
# (arms share the control arm, correlation ratio / (1 + ratio)) and returns
# the familywise error rate, the pairwise rates and the probabilities of k
# arms passing each stage. Processed in chunks to limit memory use.
tte_simulate <- function(J, arms, alpha, power, S, ratio, seed, n_sim,
                         have_D = FALSE, E = NULL, efficacy_stop = FALSE,
                         binding = TRUE, chunk = 50000) {
  if (!is.null(seed)) set.seed(seed)
  K <- arms - 1
  Jm1 <- J - 1
  S <- as.matrix(S)
  use_eff <- !is.null(E)
  B <- tte_mat_sqrt(S)
  qa <- stats::qnorm(1 - alpha)
  qo <- stats::qnorm(1 - power)
  qe <- if (use_eff) stats::qnorm(1 - E) else rep(NA_real_, J)
  wa <- sqrt(ratio / (ratio + 1))
  wk <- sqrt(1 / (ratio + 1))
  draw <- function(n) matrix(stats::rnorm(n * J), n, J) %*% t(B)
  column <- function(L, j) do.call(cbind, lapply(L, function(M) M[, j]))

  cnt <- list(esum = 0, p = matrix(0, J, K + 1), passJ = 0, anyJ = 0,
              ppassJ = 0, anyppJ = 0, allppJ = 0, i_anyJ = 0, i_ppassJ = 0,
              i_anyppJ = 0, i_allppJ = 0)
  done <- 0
  while (done < n_sim) {
    n <- min(chunk, n_sim - done)
    x0 <- draw(n)                                    # shared control part
    z <- lapply(seq_len(K), function(k) wa * x0 + wk * draw(n))
    P <- PP <- ED <- vector("list", K)
    for (k in seq_len(K)) {
      Pk <- PPk <- matrix(FALSE, n, J)
      EDk <- matrix(FALSE, n, max(Jm1, 1))
      prev_p <- prev_pp <- rep(TRUE, n)
      prev_ed <- rep(FALSE, n)
      for (j in seq_len(J)) {
        zj <- z[[k]][, j]
        p <- (zj > qa[j]) & prev_p                   # passes on alpha bounds
        pp <- (zj > qo[j]) & prev_pp                 # passes on power bounds
        if (!binding && j != J) {
          p[] <- TRUE
          pp[] <- TRUE
        }
        if (use_eff && j != J) {
          ed <- prev_ed | ((zj > qe[j]) & prev_p)    # stopped for efficacy
          p[ed] <- FALSE
          pp[ed] <- FALSE
          EDk[, j] <- ed
          prev_ed <- ed
        }
        Pk[, j] <- p
        PPk[, j] <- pp
        prev_p <- p
        prev_pp <- pp
      }
      P[[k]] <- Pk
      PP[[k]] <- PPk
      ED[[k]] <- EDk
    }
    # simultaneous stopping: the trial stops once any arm crosses efficacy
    if (use_eff && efficacy_stop && K > 1) {
      for (l in seq_len(K)) {
        others <- setdiff(seq_len(K), l)
        for (j in seq_len(Jm1)) {
          hit <- Reduce(`|`, lapply(others, function(k) ED[[k]][, j]))
          if (any(hit)) {
            P[[l]][hit, j:J] <- FALSE
            PP[[l]][hit, j:J] <- FALSE
          }
        }
      }
    }
    # number of arms passing stage j: arms continuing plus arms already
    # stopped for efficacy (each counted once)
    for (j in seq_len(J)) {
      npj <- rowSums(column(P, j))
      if (use_eff) npj <- npj + rowSums(column(ED, min(j, Jm1)))
      for (kk in 0:K) cnt$p[j, kk + 1] <- cnt$p[j, kk + 1] + sum(npj == kk)
    }
    PJ <- column(P, J)
    PPJ <- column(PP, J)
    npJ <- rowSums(PJ)
    pnpJ <- rowSums(PPJ)
    if (use_eff) {
      EDJ <- column(ED, Jm1)
      cnt$esum <- cnt$esum + sum(EDJ)
      npJ <- npJ + rowSums(EDJ)
      pnpJ <- pnpJ + rowSums(EDJ)
    }
    cnt$passJ <- cnt$passJ + sum(PJ)
    cnt$anyJ <- cnt$anyJ + sum(npJ > 0)
    cnt$ppassJ <- cnt$ppassJ + sum(PPJ)
    cnt$anyppJ <- cnt$anyppJ + sum(pnpJ > 0)
    cnt$allppJ <- cnt$allppJ + sum(pnpJ == K)
    if (have_D) {
      # maximum FWER when the I and D outcomes differ: final stage only
      iP <- do.call(cbind, lapply(z, function(M) M[, J] > qa[J]))
      iPP <- do.call(cbind, lapply(z, function(M) M[, J] > qo[J]))
      cnt$i_anyJ <- cnt$i_anyJ + sum(rowSums(iP) > 0)
      cnt$i_ppassJ <- cnt$i_ppassJ + sum(iPP)
      cnt$i_anyppJ <- cnt$i_anyppJ + sum(rowSums(iPP) > 0)
      cnt$i_allppJ <- cnt$i_allppJ + sum(rowSums(iPP) == K)
    }
    done <- done + n
  }

  probs <- cnt$p / n_sim
  dimnames(probs) <- list(paste("stage", seq_len(J)), paste0("k=", 0:K))
  fwer <- cnt$anyJ / n_sim
  res <- list(probs = probs,
              pw_alpha = (cnt$passJ + cnt$esum) / (K * n_sim),
              fwer = fwer, fwer_se = sqrt(fwer * (1 - fwer) / n_sim),
              pw_power = (cnt$ppassJ + cnt$esum) / (K * n_sim),
              any_power = cnt$anyppJ / n_sim,
              all_power = cnt$allppJ / n_sim)
  if (have_D) {
    res$pw_alpha <- alpha[J]
    res$fwer <- cnt$i_anyJ / n_sim
    res$fwer_se <- sqrt(res$fwer * (1 - res$fwer) / n_sim)
    res$any_power <- cnt$i_anyppJ / n_sim
    res$pw_power <- cnt$i_ppassJ / (K * n_sim)
    res$all_power <- cnt$i_allppJ / n_sim
  }
  res
}

# ---------------------------------------------------------------------------
# User-facing function
# ---------------------------------------------------------------------------

#' Multi-arm multi-stage (MAMS) design for a time-to-event outcome
#'
#' Designs a multi-arm multi-stage trial comparing several experimental arms
#' with a common control on a time-to-event outcome. At each interim analysis
#' an experimental arm continues only if its estimated hazard ratio against
#' control is below a critical value (stopping for lack of benefit); optional
#' efficacy boundaries can also be used. Interim analyses may use an
#' intermediate outcome (I, for example progression-free survival) and the
#' final analysis a definitive outcome (D, for example overall survival).
#' Each analysis takes place when a target number of control-arm events has
#' been observed.
#'
#' For each stage the function finds the smallest number of control-arm
#' events giving the stage-wise power, under exponential survival and
#' piecewise uniform accrual, then the stage end times, the cumulative
#' numbers of patients and events, and the critical hazard ratios. The
#' overall pairwise error rate and power are multivariate normal
#' probabilities, with correlation \eqn{\sqrt{e_i / e_j}} between stage-wise
#' statistics and an attenuation factor \eqn{c = 1.1 \times} \code{corr} for
#' the final stage when the I and D outcomes differ (Royston et al. 2011).
#' The familywise error rate (FWER) is estimated by simulation under the
#' global null hypothesis. When the I and D outcomes differ, the reported
#' FWER is its maximum, which depends on the final stage only.
#'
#' @param arms Number of arms recruiting at each stage, including control.
#'   A single value is used for every stage. Must not increase over stages.
#' @param accrual Overall accrual rate (patients per time unit, all arms
#'   together) during each stage. A single value is used for every stage.
#' @param alpha One-sided significance level for each stage. Its length sets
#'   the number of stages. Interim values are typically large (for example
#'   0.5 and 0.25) and the final value is the design significance level.
#' @param power Power for each stage, same length as \code{alpha}.
#' @param hr1 Target hazard ratio (experimental versus control) under the
#'   alternative hypothesis, for the I and D outcomes: one value (same for
#'   both) or two values \code{c(I, D)}.
#' @param surv_time,surv_prob Control-arm survival probability
#'   \code{surv_prob} at time \code{surv_time}, for the I and D outcomes (one
#'   or two values each). The default \code{surv_prob = 0.5} makes
#'   \code{surv_time} the median survival time.
#' @param hr0 Hazard ratio under the null hypothesis, one or two values.
#'   Defaults to 1.
#' @param ratio Allocation ratio: patients allocated to each experimental
#'   arm for every patient allocated to control.
#' @param corr Correlation between the treatment effects on the I and D
#'   outcomes, used only when they differ. The default 0.6 comes from cancer
#'   trials (Royston et al. 2011); a sensitivity analysis over 0.4 to 0.8 is
#'   advisable.
#' @param time_unit Label of the time unit used by \code{surv_time},
#'   \code{accrual} and the stage times. Used for display only.
#' @param accrual_stop Optional time at which recruitment stops. It must fall
#'   within the final stage.
#' @param efficacy Efficacy stopping boundaries at the interim analyses:
#'   \code{"none"} (default), \code{"hp"} (Haybittle-Peto, constant p-value,
#'   0.0005 unless \code{efficacy_p} is given), \code{"obf"} (O'Brien-Fleming
#'   type) or \code{"custom"} (one p-value per interim analysis in
#'   \code{efficacy_p}). Only available when the I and D outcomes are the
#'   same.
#' @param efficacy_p P-value boundary (\code{"hp"}) or boundaries
#'   (\code{"custom"}) for efficacy.
#' @param efficacy_stop If \code{TRUE}, the error rates assume the whole trial
#'   stops as soon as one arm crosses an efficacy boundary.
#' @param binding If \code{TRUE} (default), the lack-of-benefit boundaries are
#'   binding when computing the error rates.
#' @param fwer If \code{TRUE} (default), the familywise error rate and the
#'   probabilities of k arms passing each stage are computed. Set to
#'   \code{FALSE} to skip the simulation.
#' @param fwer_control Optional target familywise error rate. The final-stage
#'   significance level is then searched to control the FWER at this value,
#'   and the design is recomputed.
#' @param n_sim Number of simulated trials for the error rates (at least
#'   100000). Defaults to 250000, or 1000000 with efficacy boundaries.
#' @param seed Optional random seed for the simulation. When given, the seed
#'   is set with \code{set.seed()} before each simulation run.
#' @param method \code{"updated"} (default) computes the critical hazard
#'   ratios with the variance \eqn{1/e + 1/e^*} of the log hazard ratio,
#'   which gives slightly larger designs with more accurate error rates.
#'   \code{"classic"} uses the variance \eqn{(1 + 1/r)/e} of the original
#'   method, and reproduces the designs published in Royston et al. (2011),
#'   Bratton et al. (2015) and Blenkinsop and Choodari-Oskooei (2019).
#'
#' @details
#' The design is found stage by stage. For stage \eqn{j} the starting number
#' of control-arm events is
#' \deqn{e_j = (1 + 1/r)(z_{\omega_j} - z_{\alpha_j})^2 /
#'       (\ln \Delta^0_j - \ln \Delta^1_j)^2,}
#' which is increased until the stage-wise power, computed from the expected
#' events in the control arm (\eqn{e_j}) and in each experimental arm
#' (\eqn{e^*_j}) under the alternative, reaches \eqn{\omega_j}.
#'
#' Arguments correspond to the options of the Stata program nstage as
#' follows: \code{arms} = arms(), \code{accrual} = accrue(), \code{alpha} =
#' alpha(), \code{power} = omega(), \code{hr0} = hr0(), \code{hr1} = hr1(),
#' \code{surv_time} = t(), \code{surv_prob} = s(), \code{ratio} = aratio(),
#' \code{corr} = corr(), \code{accrual_stop} = tstop(), \code{efficacy} =
#' esb(), \code{binding = FALSE} = nonbinding, \code{fwer = FALSE} =
#' nofwer, \code{fwer_control} = fwercontrol(), \code{n_sim} = fwerreps(),
#' \code{method = "classic"} = old. The number of stages is the length of
#' \code{alpha}.
#'
#' @return An object of class \code{"clinss_result"} (endpoint
#'   \code{"mams_survival"}). Besides the usual components, it contains
#'   \code{tables$stages} (one row per stage: arms, alpha, achieved power,
#'   hazard ratios, critical hazard ratio, stage length and end time,
#'   cumulative patients and events), \code{tables$arms_passing}
#'   (probabilities of k experimental arms passing each stage under the
#'   global null hypothesis, when simulated), \code{operating} (pairwise error
#'   rate and power, FWER and its simulation standard error, power for any
#'   and for all effective arms) and \code{notes}. \code{n} gives the final
#'   cumulative numbers of control and experimental patients.
#'
#' @references
#' Royston P, Parmar MKB, Qian W (2003). Novel designs for multi-arm clinical
#' trials with survival outcomes with an application in ovarian cancer.
#' \emph{Statistics in Medicine} 22:2239-2256.
#'
#' Barthel FM-S, Royston P, Parmar MKB (2009). A menu-driven facility for
#' sample-size calculation in novel multiarm, multistage randomized
#' controlled trials with a time-to-event outcome. \emph{Stata Journal}
#' 9:505-523.
#'
#' Royston P, Barthel FM-S, Parmar MKB, Choodari-Oskooei B, Isham V (2011).
#' Designs for clinical trials with time-to-event outcomes based on stopping
#' guidelines for lack of benefit. \emph{Trials} 12:81.
#' \doi{10.1186/1745-6215-12-81}
#'
#' Bratton DJ, Choodari-Oskooei B, Royston P (2015). A menu-driven facility
#' for sample-size calculation in multiarm, multistage randomized controlled
#' trials with time-to-event outcomes: Update. \emph{Stata Journal}
#' 15:350-368.
#'
#' Blenkinsop A, Choodari-Oskooei B (2019). Multiarm, multistage randomized
#' controlled trials with stopping boundaries for efficacy and lack of
#' benefit: An update to nstage. \emph{Stata Journal} 19:782-802.
#'
#' @examples
#' # STAMPEDE-type design: 6 arms, 4 stages, I-outcome median 2 years,
#' # D-outcome median 4 years, 2:1 control:experimental allocation
#' res <- ss_mams_survival(arms = c(6, 5, 3, 2), accrual = 500,
#'                         alpha = c(0.5, 0.25, 0.1, 0.025),
#'                         power = c(0.95, 0.95, 0.95, 0.9),
#'                         hr1 = 0.75, surv_time = c(2, 4), ratio = 0.5,
#'                         fwer = FALSE)
#' res
#' summary(res)
#' cat(report(res))
#'
#' @export
ss_mams_survival <- function(arms, accrual, alpha, power, hr1, surv_time,
                             surv_prob = 0.5, hr0 = 1, ratio = 1, corr = 0.6,
                             time_unit = c("year", "6 months", "quarter",
                                           "month", "week", "day",
                                           "unspecified"),
                             accrual_stop = NULL,
                             efficacy = c("none", "hp", "obf", "custom"),
                             efficacy_p = NULL, efficacy_stop = FALSE,
                             binding = TRUE, fwer = TRUE, fwer_control = NULL,
                             n_sim = NULL, seed = NULL,
                             method = c("updated", "classic")) {
  time_unit <- match.arg(time_unit)
  efficacy <- match.arg(efficacy)
  method <- match.arg(method)

  # ---- input checks
  J <- length(alpha)
  if (J < 1L) stop("`alpha` must contain at least one value.", call. = FALSE)
  if (length(arms) == 1L) arms <- rep(arms, J)
  if (length(accrual) == 1L) accrual <- rep(accrual, J)
  if (length(arms) != J || length(accrual) != J || length(power) != J) {
    stop("`arms`, `accrual` and `power` must have one value per stage ",
         "(the length of `alpha`), or a single value.", call. = FALSE)
  }
  if (any(!is.finite(alpha)) || any(alpha <= 0 | alpha >= 1)) {
    stop("`alpha` values must be strictly between 0 and 1.", call. = FALSE)
  }
  if (any(!is.finite(power)) || any(power <= 0 | power >= 1)) {
    stop("`power` values must be strictly between 0 and 1.", call. = FALSE)
  }
  if (any(arms < 2) || any(arms != round(arms))) {
    stop("`arms` must contain whole numbers of at least 2.", call. = FALSE)
  }
  if (any(diff(arms) > 0)) {
    stop("The number of arms must not increase over stages.", call. = FALSE)
  }
  if (any(accrual <= 0)) {
    stop("`accrual` values must be positive.", call. = FALSE)
  }
  check_positive(ratio, "ratio")
  if (!is.numeric(corr) || length(corr) != 1L || corr < 0 || corr > 1) {
    stop("`corr` must be a single value in [0, 1].", call. = FALSE)
  }
  two_values <- function(x, name) {
    if (length(x) == 1L) x <- rep(x, 2)
    if (length(x) != 2L || any(!is.finite(x))) {
      stop(sprintf("`%s` must have one or two values.", name), call. = FALSE)
    }
    if (J == 1L && x[1] != x[2]) {
      stop(sprintf(paste0("A single-stage design has one outcome: give one ",
                          "value for `%s`."), name), call. = FALSE)
    }
    x
  }
  hr0 <- two_values(hr0, "hr0")
  hr1 <- two_values(hr1, "hr1")
  surv_time <- two_values(surv_time, "surv_time")
  surv_prob <- two_values(surv_prob, "surv_prob")
  if (any(hr0 <= 0) || any(hr1 <= 0)) {
    stop("Hazard ratios must be positive.", call. = FALSE)
  }
  if (any(hr0 == hr1)) stop("`hr0` and `hr1` must differ.", call. = FALSE)
  if (any(surv_time <= 0)) {
    stop("`surv_time` values must be positive.", call. = FALSE)
  }
  if (any(surv_prob <= 0 | surv_prob >= 1)) {
    stop("`surv_prob` values must be strictly between 0 and 1.", call. = FALSE)
  }
  if (is.null(accrual_stop)) accrual_stop <- 0
  if (accrual_stop < 0) {
    stop("`accrual_stop` must be positive.", call. = FALSE)
  }
  use_eff <- efficacy != "none"
  if (use_eff && J < 2L) {
    stop("Efficacy boundaries need at least two stages.", call. = FALSE)
  }
  if (is.null(n_sim)) n_sim <- if (use_eff) 1e6 else 250000
  if (n_sim < 1e5) {
    stop("`n_sim` should be at least 100000.", call. = FALSE)
  }
  if (!is.null(fwer_control)) {
    check_prob(fwer_control, "fwer_control")
    if (J < 2L) {
      stop("`fwer_control` needs at least two stages.", call. = FALSE)
    }
    fwer <- TRUE
  }
  classic <- method == "classic"
  c_att <- 1.1 * corr          # attenuation factor (Royston et al. 2011)
  notes <- character(0)

  design_for <- function(alpha_vec) {
    tte_stage_design(J, accrual, alpha_vec, arms, hr0, hr1, power, ratio,
                     surv_time, surv_prob, accrual_stop, classic)
  }
  des <- design_for(alpha)
  K <- arms[1] - 1
  have_D <- des$have_D
  if (use_eff && have_D) {
    stop("Efficacy boundaries are only available when the I and D outcomes ",
         "are the same (identical `surv_time` and `surv_prob`).", call. = FALSE)
  }

  op <- list(pw_alpha = NA_real_, pw_power = NA_real_, fwer = NA_real_,
             fwer_se = NA_real_, any_power = NA_real_, all_power = NA_real_,
             fwer_type = if (have_D) "maximum" else "exact",
             alpha_final_fwer = NA_real_)
  probs <- NULL
  E <- NULL
  deltaE <- NULL

  # ---- single-stage design
  if (J == 1L) {
    op$pw_alpha <- alpha[1]
    op$pw_power <- des$omegaS[1]
    if (fwer && K > 1) {
      sim <- tte_simulate(1, arms[1], des$alphaS, power, matrix(1), ratio,
                          seed, n_sim)
      op$fwer <- sim$fwer
      op$fwer_se <- sim$fwer_se
    } else if (K == 1) {
      op$fwer <- alpha[1]
    }
  } else {
    # ---- multi-stage design
    if (!have_D && !is.null(fwer_control) && binding) {
      binding <- FALSE
      notes <- c(notes, paste0("Lack-of-benefit boundaries are treated as ",
                               "non-binding to control the FWER."))
    }
    cr <- tte_stage_corr(des, c_att)
    op$pw_alpha <- cr$pw_alpha
    op$pw_power <- cr$pw_power
    R <- cr$R

    run_sim <- function(des, R, alpha_vec) {
      E_vec <- NULL
      if (use_eff) {
        E_vec <- tte_efficacy_bounds(efficacy, efficacy_p, J,
                                     alpha_vec[J], R[J, ]^2)
      }
      sim <- tte_simulate(J, arms[1], alpha_vec, power, R, ratio, seed, n_sim,
                          have_D = have_D, E = E_vec,
                          efficacy_stop = efficacy_stop, binding = binding)
      sim$E <- E_vec
      sim
    }

    if (fwer) {
      if (K == 1 && !use_eff && binding && is.null(fwer_control)) {
        # two-arm design: exact probabilities, no simulation needed
        probs <- matrix(NA_real_, J, 2)
        for (j in seq_len(J)) {
          p1 <- tte_pmvn(des$zalphaS[1:j], R[1:j, 1:j, drop = FALSE])
          probs[j, ] <- c(1 - p1, p1)
        }
        dimnames(probs) <- list(paste("stage", seq_len(J)), c("k=0", "k=1"))
        op$fwer <- if (have_D) alpha[J] else op$pw_alpha
      } else {
        sim <- run_sim(des, R, alpha)
        alpha_cur <- alpha
        if (!is.null(fwer_control)) {
          # search for the final-stage alpha that controls the FWER
          target <- fwer_control
          x1 <- alpha[J]
          y1 <- sim$fwer
          aJ <- target / (2 * K)
          count <- 0
          while (count < 3) {
            if (!is.finite(aJ) || aJ <= 0 || aJ >= 1) {
              stop("The FWER control search failed.", call. = FALSE)
            }
            alpha_cur <- c(alpha[seq_len(J - 1)], aJ)
            des <- design_for(alpha_cur)
            cr <- tte_stage_corr(des, c_att)
            R <- cr$R
            op$pw_alpha <- cr$pw_alpha
            op$pw_power <- cr$pw_power
            sim <- run_sim(des, R, alpha_cur)
            yc <- sim$fwer
            if (count == 0) {
              x2 <- aJ
              y2 <- yc
              if (y2 != y1) aJ <- ((y2 - target) * x1 + (target - y1) * x2) /
                  (y2 - y1)
            }
            if (count == 1) {
              d <- target - yc
              if (d > 0) count <- count + 1 else aJ <- aJ + d / K
            }
            count <- count + 1
          }
          op$alpha_final_fwer <- alpha_cur[J]
          notes <- c(notes, sprintf(paste0(
            "The final-stage alpha was replaced by %.4f to control the ",
            "FWER at %s."), alpha_cur[J], format(fwer_control)))
        }
        op$fwer <- sim$fwer
        op$fwer_se <- sim$fwer_se
        op$any_power <- sim$any_power
        op$all_power <- sim$all_power
        if (use_eff || !binding) {
          op$pw_alpha <- sim$pw_alpha
          op$pw_power <- sim$pw_power
        }
        probs <- sim$probs
        if (use_eff) {
          E <- sim$E
          se_e <- if (classic) sqrt(des$fac / des$eS) else
            sqrt(1 / des$eS + 1 / des$eSstar)
          deltaE <- exp(log(des$hr0S) + des$sgn * stats::qnorm(E) * se_e)
        }
      }
    }
  }
  notes <- c(des$notes, notes)
  if (accrual_stop > 0) {
    notes <- c(notes, sprintf("Recruitment stops at time %s.",
                              format(accrual_stop)))
  }

  # ---- stage-wise table
  stages <- data.frame(
    stage = seq_len(J), arms = des$arms, alpha = des$alphaS,
    power = des$omegaS, hr0 = des$hr0S, hr1 = des$hr1S,
    crit_hr = exp(des$lndelS))
  if (!is.null(E)) {
    stages$alpha_eff <- E
    stages$crit_hr_eff <- deltaE
  }
  stages$length <- c(des$tS[1], diff(des$tS))
  stages$time <- des$tS
  stages$n_total <- des$ntotS
  stages$n_control <- des$nS
  stages$n_exper <- des$nexpS
  stages$events_total <- des$etotS
  stages$events_control <- des$eS
  stages$events_exper <- des$eexpS

  tables <- list(stages = stages)
  if (!is.null(probs)) tables$arms_passing <- as.data.frame(probs)

  rules <- if (binding) "binding lack-of-benefit boundaries" else
    "non-binding lack-of-benefit boundaries"
  if (use_eff) {
    rules <- paste0(rules, "; efficacy (",
                    switch(efficacy, hp = "Haybittle-Peto",
                           obf = "O'Brien-Fleming type", custom = "custom"),
                    ")", if (efficacy_stop) ", trial stops when an arm crosses it"
                    else "")
  }

  res <- new_clinss_result(
    n = c(control = as.integer(des$nS[J]),
          experimental = as.integer(des$nexpS[J])),
    n_total = as.integer(des$ntotS[J]),
    power_target = power[J],
    power_achieved = op$pw_power,
    alpha = des$alphaS[J],
    sides = 1L,
    hypothesis = "superiority",
    method = "Multi-Arm Multi-Stage Design, Time-to-Event Outcome",
    reference = REF_MAMS_SURVIVAL,
    parameters = list(stages = J, arms = arms, accrual = accrual,
                      alpha = alpha, power = power, hr0 = hr0, hr1 = hr1,
                      surv_time = surv_time, surv_prob = surv_prob,
                      median_I = des$median1, median_D = des$medianJ,
                      ratio = ratio,
                      corr = if (have_D) corr else NULL,
                      time_unit = time_unit,
                      accrual_stop = if (accrual_stop > 0) accrual_stop else NULL,
                      stopping_rules = rules,
                      fwer_control = fwer_control,
                      n_sim = if (fwer && (K > 1 || use_eff)) n_sim else NULL,
                      seed = seed, method = method),
    endpoint = "mams_survival")
  res$tables <- tables
  res$operating <- op
  res$outcomes <- if (J == 1L) "single" else if (have_D) "I_D" else "same"
  res$correlation <- if (J > 1L) R else NULL
  res$notes <- notes
  res$call <- match.call()
  res
}

# ---------------------------------------------------------------------------
# Display helpers (used by print.clinss_result and report)
# ---------------------------------------------------------------------------

#' @noRd
tte_unit_label <- function(unit) {
  switch(unit, year = "years", "6 months" = "6-month periods",
         quarter = "quarters", month = "months", week = "weeks", day = "days",
         "time units")
}

#' @noRd
print_mams_survival <- function(x, digits = 4, full = FALSE) {
  p <- x$parameters
  op <- x$operating
  st <- x$tables$stages
  J <- p$stages
  K <- p$arms[1] - 1
  fmt <- function(v) formatC(v, format = "f", digits = digits)
  cat(x$method, "\n", strrep("-", nchar(x$method)), "\n", sep = "")
  cat(sprintf("Design:            %d arms at stage 1 (control + %d experimental), %d stage%s\n",
              p$arms[1], K, J, if (J > 1) "s" else ""))
  if (x$outcomes == "I_D") {
    cat(sprintf("Outcomes:          intermediate (I) at stages 1 to %d, definitive (D) at stage %d\n",
                J - 1, J))
  } else if (x$outcomes == "same") {
    cat("Outcomes:          the same outcome at every stage\n")
  }
  if (J > 1) cat(sprintf("Stopping rules:    %s\n", p$stopping_rules))
  cat(sprintf("n (control):       %d\n", x$n[["control"]]))
  cat(sprintf("n (experimental):  %d\n", x$n[["experimental"]]))
  cat(sprintf("n (total):         %d\n", x$n_total))
  cat(sprintf("Events (total):    %d (%d control)\n",
              as.integer(round(st$events_total[J])),
              as.integer(round(st$events_control[J]))))
  cat(sprintf("Duration:          %.2f %s\n", st$time[J],
              tte_unit_label(p$time_unit)))
  cat(sprintf("Pairwise power:    %s\n", fmt(op$pw_power)))
  cat(sprintf("Pairwise alpha:    %s (one-sided)\n", fmt(op$pw_alpha)))
  if (K > 1 && !is.na(op$fwer)) {
    lab <- if (op$fwer_type == "maximum") "Max. FWER:         " else
      "FWER:              "
    cat(sprintf("%s%s (SE %s, %s simulations)\n", lab, fmt(op$fwer),
                fmt(op$fwer_se),
                format(p$n_sim, scientific = FALSE, big.mark = "")))
  }

  tab <- format_stage_table(st)
  if (full) {
    cat("\nStages, patients and events are cumulative (all columns)\n")
  } else {
    cat("\nStages (patients and events are cumulative)\n")
    tab <- tab[, c("stage", "arms", "alpha", "power", "crit_hr",
                   if (!is.null(st$alpha_eff)) c("alpha_eff", "crit_hr_eff"),
                   "time", "n_total", "events_total", "events_control")]
    names(tab)[names(tab) == "alpha_eff"] <- "p_eff"
    names(tab)[names(tab) == "crit_hr_eff"] <- "crit_eff"
    names(tab)[names(tab) == "n_total"] <- "patients"
    names(tab)[names(tab) == "events_total"] <- "events"
    names(tab)[names(tab) == "events_control"] <- "ctrl_events"
  }
  print(tab, row.names = FALSE)
  if (length(x$notes)) {
    cat("\n", paste0("Note: ", x$notes, collapse = "\n"), "\n", sep = "")
  }
  invisible(x)
}

#' @noRd
format_stage_table <- function(st) {
  out <- st
  for (nm in intersect(c("alpha", "alpha_eff"), names(out))) {
    out[[nm]] <- formatC(st[[nm]], format = "f", digits = 4)
  }
  for (nm in intersect(c("power", "hr0", "hr1", "crit_hr", "crit_hr_eff"),
                       names(out))) {
    out[[nm]] <- formatC(st[[nm]], format = "f", digits = 3)
  }
  for (nm in intersect(c("length", "time"), names(out))) {
    out[[nm]] <- formatC(st[[nm]], format = "f", digits = 2)
  }
  for (nm in intersect(c("n_total", "n_control", "n_exper", "events_total",
                         "events_control", "events_exper"), names(out))) {
    out[[nm]] <- formatC(round(st[[nm]]), format = "d")
  }
  out[is.na(st)] <- "."
  out
}

#' @noRd
summary_mams_survival <- function(x) {
  op <- x$operating
  if (!is.null(x$tables$arms_passing)) {
    cat("\nProbability of k experimental arms passing each stage",
        "(global null hypothesis)\n")
    print(round(x$tables$arms_passing, 3))
  }
  if (!is.na(op$any_power)) {
    cat("\nWhen every experimental arm has the target effect:\n")
    cat(sprintf("  Power for at least one arm:  %.4f\n", op$any_power))
    cat(sprintf("  Power for all arms:          %.4f\n", op$all_power))
  }
  if (!is.null(x$correlation)) {
    cat("\nCorrelation between stage-wise test statistics\n")
    print(round(x$correlation, 3))
  }
  invisible(x)
}

#' @noRd
tte_unit_singular <- function(unit) {
  switch(unit, year = "year", "6 months" = "6-month period",
         quarter = "quarter", month = "month", week = "week", day = "day",
         "time unit")
}

#' @noRd
join_and <- function(v) {
  v <- as.character(v)
  if (length(v) <= 1L) return(v)
  paste(paste(v[-length(v)], collapse = ", "), "and", v[length(v)])
}

#' @noRd
report_mams_survival <- function(x) {
  p <- x$parameters
  st <- x$tables$stages
  op <- x$operating
  J <- p$stages
  K <- p$arms[1] - 1
  unit1 <- tte_unit_singular(p$time_unit)
  units <- tte_unit_label(p$time_unit)
  fmt3 <- function(v) formatC(v, format = "f", digits = 3)
  num <- function(v) vapply(v, format, character(1), scientific = FALSE)
  ev_c <- round(st$events_control)

  txt <- sprintf(paste0(
    "A %d-arm, %d-stage multi-arm multi-stage design comparing %d ",
    "experimental arm%s with a common control on a time-to-event outcome ",
    "will be used (Royston et al. 2011)."),
    p$arms[1], J, K, if (K > 1) "s" else "")
  if (J > 1) {
    if (x$outcomes == "I_D") {
      txt <- paste0(txt, sprintf(paste0(
        " Interim analyses for lack of benefit use the intermediate outcome ",
        "and take place after %s control-arm events; the final analysis uses ",
        "the definitive outcome after %d control-arm events."),
        join_and(ev_c[-J]), as.integer(ev_c[J])))
    } else {
      txt <- paste0(txt, sprintf(paste0(
        " Interim analyses for lack of benefit take place after %s ",
        "control-arm events and the final analysis after %d control-arm ",
        "events."), join_and(ev_c[-J]), as.integer(ev_c[J])))
    }
    txt <- paste0(txt, sprintf(paste0(
      " At %s an experimental arm continues only if its estimated hazard ",
      "ratio against control is below %s (one-sided significance level%s %s)."),
      if (J > 2) "the interim analyses" else "the interim analysis",
      join_and(fmt3(st$crit_hr[-J])), if (J > 2) "s" else "",
      join_and(num(st$alpha[-J]))))
    if (!is.null(st$alpha_eff)) {
      txt <- paste0(txt, sprintf(paste0(
        " An arm may also stop early for efficacy if its estimated hazard ",
        "ratio is below %s (nominal p-value%s %s)."),
        join_and(fmt3(st$crit_hr_eff[-J])), if (J > 2) "s" else "",
        join_and(num(signif(st$alpha_eff[-J], 3)))))
    }
  }
  txt <- paste0(txt, sprintf(paste0(
    " At the %s analysis a one-sided significance level of %s gives %.0f%% ",
    "power to detect a hazard ratio of %s (critical hazard ratio %s)."),
    if (J > 1) "final" else "", format(st$alpha[J]), 100 * st$power[J],
    format(st$hr1[J]), fmt3(st$crit_hr[J])))
  txt <- gsub("At the  analysis", "At the analysis", txt, fixed = TRUE)

  acc <- if (length(unique(p$accrual)) == 1L) {
    sprintf("an overall accrual rate of %s patients per %s",
            format(p$accrual[1]), unit1)
  } else {
    sprintf("overall accrual rates of %s patients per %s in stages 1 to %d",
            join_and(num(p$accrual)), unit1, J)
  }
  surv <- if (x$outcomes == "I_D") {
    sprintf(paste0("control-arm survival probabilities of %s at %s %s for ",
                   "the intermediate outcome and %s at %s %s for the ",
                   "definitive outcome"),
            format(p$surv_prob[1]), format(p$surv_time[1]), units,
            format(p$surv_prob[2]), format(p$surv_time[2]), units)
  } else {
    sprintf("a control-arm survival probability of %s at %s %s",
            format(p$surv_prob[1]), format(p$surv_time[1]), units)
  }
  alloc <- if (p$ratio == 1) "equal allocation to all arms" else
    sprintf("%s patients allocated to each experimental arm for every control patient",
            format(p$ratio))
  txt <- paste0(txt, sprintf(paste0(
    " Assuming %s, exponential survival with %s, and %s, the trial ",
    "requires %d patients (%d control, %d experimental) and %d events ",
    "(%d control), with an expected duration of %.1f %s."),
    acc, surv, alloc, x$n_total, x$n[["control"]], x$n[["experimental"]],
    as.integer(round(st$events_total[J])), as.integer(ev_c[J]), st$time[J],
    units))

  if (J > 1) {
    txt <- paste0(txt, sprintf(paste0(
      " The overall pairwise type I error rate is %.4f and the pairwise ",
      "power %.1f%%."), op$pw_alpha, 100 * op$pw_power))
  }
  if (K > 1 && !is.na(op$fwer)) {
    txt <- paste0(txt, sprintf(paste0(
      " The %sfamilywise error rate, estimated from %s simulated trials ",
      "under the global null hypothesis, is %.4f."),
      if (op$fwer_type == "maximum") "maximum " else "",
      format(p$n_sim, scientific = FALSE, big.mark = ","), op$fwer))
  }
  txt
}
