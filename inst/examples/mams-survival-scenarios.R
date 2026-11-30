# mams-survival-scenarios.R
# Six arm-dropping scenarios for a 4-arm, 3-stage multi-arm multi-stage design
# with a time-to-event outcome (time unit: week).
#
# Common assumptions
#   - overall accrual: 2 patients per week in every stage
#   - one-sided alpha by stage: 0.5, 0.25, 0.025
#   - power by stage: 0.95, 0.95, 0.90
#   - target hazard ratio: 0.50 (intermediate outcome I, stages 1 and 2) and
#     0.49 (definitive outcome D, stage 3)
#   - control-arm survival: 25% at 10 weeks (I) and 6% at 26 weeks (D)
#   - correlation between treatment effects on I and D: corr = 1
#
# The scenarios differ by the number of arms still recruiting at each stage
# (control included): 4 arms at stage 1, then arms dropped at stage 2 and/or 3.

library(clinss)

design <- function(arms) {
  ss_mams_survival(arms = arms, accrual = 2, alpha = c(0.5, 0.25, 0.025),
                   power = c(0.95, 0.95, 0.9), hr1 = c(0.5, 0.49),
                   surv_time = c(10, 26), surv_prob = c(0.25, 0.06),
                   corr = 1, time_unit = "week", seed = 123)
}

# 1) No arm dropped at the first or second interim analysis
res1 <- design(c(4, 4, 4))
# 2) No arm dropped at the first interim analysis, 1 experimental arm dropped
#    at the second
res2 <- design(c(4, 4, 3))
# 3) No arm dropped at the first interim analysis, 2 experimental arms dropped
#    at the second
res3 <- design(c(4, 4, 2))
# 4) 1 experimental arm dropped at the first interim analysis, none at the
#    second
res4 <- design(c(4, 3, 3))
# 5) 1 experimental arm dropped at the first interim analysis and 1 at the
#    second
res5 <- design(c(4, 3, 2))
# 6) 2 experimental arms dropped at the first interim analysis, none at the
#    second
res6 <- design(c(4, 2, 2))

res1            # compact view
summary(res1)   # full stage table, arms-passing probabilities, assumptions
cat(report(res1), "\n")

# One row per scenario, for a comparison table
scenarios <- list(res1, res2, res3, res4, res5, res6)
comparison <- do.call(rbind, lapply(scenarios, as.data.frame))
comparison$scenario <- 1:6
comparison$arms <- c("4-4-4", "4-4-3", "4-4-2", "4-3-3", "4-3-2", "4-2-2")
comparison[, c("scenario", "arms", "n_total", "n_control", "n_experimental",
               "events_total", "events_control", "duration",
               "power_achieved", "pairwise_alpha", "fwer")]

# Stage-wise detail of one scenario
res2$tables$stages

# Graph suggestions (not run):
# 1. Total patients and trial duration by scenario, to show the saving from
#    dropping arms:
#    barplot(comparison$n_total, names.arg = comparison$arms,
#            ylab = "Total patients", xlab = "Arms recruiting at stages 1-2-3")
# 2. Cumulative patients over time, one line per scenario (stage end times
#    on the x axis):
#    plot(res1$tables$stages$time, res1$tables$stages$n_total, type = "b",
#         xlab = "Weeks", ylab = "Cumulative patients")
#    lines(res6$tables$stages$time, res6$tables$stages$n_total, type = "b",
#          lty = 2)
# 3. Critical hazard ratio by stage (lack-of-benefit boundaries):
#    plot(res1$tables$stages$stage, res1$tables$stages$crit_hr, type = "b",
#         xlab = "Stage", ylab = "Critical hazard ratio", ylim = c(0.5, 1))
