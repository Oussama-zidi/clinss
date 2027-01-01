# clinss

<!-- badges: start -->
[![R CMD check](https://github.com/Oussama-zidi/clinss/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/Oussama-zidi/clinss/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

Sample size and power calculations for clinical trials, organized the way
trial statisticians think: by endpoint (continuous, binary, time-to-event,
...), design (one group, parallel, paired, stratified, multi-arm
multi-stage), and hypothesis (superiority, non-inferiority, superiority by a
margin, equivalence).

## Design principles

1. **Primary references.** Every procedure cites the published methods it
   implements (Julious; Chow, Shao & Wang; Farrington & Manning; Wu, Li &
   Zhu; Royston et al.; ...).
2. **Exact power, then search.** Each procedure has a `power_*()` engine
   (exact where feasible, e.g., noncentral t) and an `ss_*()` wrapper that
   finds the smallest integer sample size reaching the target power.
   Confidence interval procedures follow the same pattern, with `ci_*()` and
   `ss_ci_*()` functions and a target width instead of a target power.
3. **Rich, self-documenting results.** Every `ss_*()` function returns a
   `clinss_result` object with sample sizes, achieved power or interval
   width, assumptions, method, and reference, plus `print()`, `summary()`, `as.data.frame()`,
   and `report()` (protocol-ready text) methods.
4. **Validation is a feature.** Every procedure is tested against published
   results and/or an independent implementation. The validation dossier is in
   `inst/validation/`.
5. **Stable interface.** From version 0.6.0, code written with clinss keeps
   working in later versions. See `?clinss_api`.

## Installation

clinss imports the `mvtnorm` package (multivariate normal probabilities).
When installing from a local tarball, install it first:

```r
install.packages("mvtnorm")
install.packages("clinss_0.6.1.tar.gz", repos = NULL, type = "source")
```

## Quick start

```r
library(clinss)

# Superiority: detect a 5-unit difference (SD 10), 90% power, alpha 0.05
res <- ss_two_means(effect = 5, sd = 10, power = 0.90, alpha = 0.05,
                    sides = 2, dropout = 0.10)
summary(res)
report(res)

# Non-inferiority
ss_two_means(effect = 0, sd = 20, margin = 10, alpha = 0.025,
             power = 0.90, hypothesis = "noninferiority")

# Equivalence (TOST), 2:1 allocation
ss_two_means(effect = 0, sd = 10, margin = 5, alpha = 0.05, power = 0.80,
             hypothesis = "equivalence", ratio = 2)

# Binary endpoint: superiority, 60% vs 40% response
ss_two_proportions(p1 = 0.60, p2 = 0.40, power = 0.90, alpha = 0.05,
                   sides = 2)

# Binary non-inferiority (Farrington-Manning score test)
ss_two_proportions(p1 = 0.85, p2 = 0.85, margin = 0.10, alpha = 0.025,
                   power = 0.90, hypothesis = "noninferiority")

# One proportion, exact binomial test
ss_one_proportion(p = 0.35, p0 = 0.20, power = 0.80, alpha = 0.05,
                  sides = 1)

# Multi-arm multi-stage, continuous endpoint: 3 treatments vs control,
# two-stage design with SCPRT futility and efficacy boundaries
ss_mams_means(delta1 = 0.545, delta0 = 0.178, k_arms = 3, power = 0.90,
              alpha = 0.05, stages = 2)

# Multi-arm multi-stage, time-to-event outcome: 6 arms, 4 stages,
# intermediate outcome (median 2 years) at interim analyses, definitive
# outcome (median 4 years) at the final analysis
res <- ss_mams_survival(arms = c(6, 5, 3, 2), accrual = 500,
                        alpha = c(0.5, 0.25, 0.1, 0.025),
                        power = c(0.95, 0.95, 0.95, 0.9),
                        hr1 = 0.75, surv_time = c(2, 4), ratio = 0.5)
res            # design, operating characteristics, stage table
summary(res)   # full stage table, arms-passing probabilities, assumptions
report(res)

# Survival: 2-year survival 70% vs 50%, 2 years of accrual and of follow-up
ss_logrank(hazard1 = hazard_rate(surv = 0.7, time = 2),
           hazard2 = hazard_rate(surv = 0.5, time = 2),
           accrual = 2, followup = 2)

# Survival, non-inferiority with a hazard ratio margin of 1.3
ss_cox(hr = 1, p_event1 = 0.4, p_event2 = 0.4,
       hypothesis = "noninferiority", margin = 1.3)

# Survival, treatment effect that starts after one year
ss_logrank_lakatos(hazard1 = c(0.4, 0.2), hazard2 = 0.4, accrual = 1,
                   followup = 3)

# Confidence interval: proportion of 30%, full width of 10 points
ss_ci_one_proportion(width = 0.10, p = 0.30)

# Confidence interval: vaccine efficacy of 70% within plus or minus 10 points
ss_ci_ve_cohort(width = 0.20, ve = 0.70, attack_rate = 0.05)

# Sensitivity table over a range of standard deviations
do.call(rbind, lapply(c(8, 10, 12), function(s)
  as.data.frame(ss_two_means(effect = 5, sd = s, power = 0.90,
                             alpha = 0.05, sides = 2))))
```

The vignette explains every module: `vignette("clinss")`.

## Package layout

```
R/
  core-package.R             package overview and API stability help pages
  core-validation.R          input checks shared by all procedures
  core-quantiles.R           z_alpha(), z_beta(), dropout, allocation
  core-result.R              clinss_result class + print/summary/as.data.frame
  core-clinss-result-class.R clinss_result help page
  core-report.R              report() protocol text
  core-search.R              search for the smallest sample size
  continuous-two-means.R     two independent means (all 4 hypotheses)
  continuous-one-mean.R      one mean and paired means
  binary-two-proportions.R   two proportions (pooled z / Farrington-Manning)
  binary-one-proportion.R    one proportion (exact binomial / z)
  mams-means.R               multi-arm multi-stage, continuous (Dunnett + SCPRT)
  mams-survival.R            multi-arm multi-stage, time-to-event outcome
  survival-core.R            hazard rates, event probabilities
  survival-one-hazard.R      one exponential hazard rate
  survival-logrank.R         logrank test, proportional hazards
  survival-lakatos.R         logrank test, non-proportional hazards
  survival-cox.R             hazard ratio, all four hypotheses
  survival-logrank-ni.R      non-inferiority logrank test
  survival-paired.R          paired survival data
  survival-win-ratio.R       win ratio, with or without strata
  ci-core.R                  shared code for confidence intervals
  ci-means.R                 one, two, paired and stratified means
  ci-proportions.R           one, two, paired and stratified proportions
  ci-vaccine.R               vaccine efficacy, cohort and case-control
  ci-auc-hazard.R            ROC curve area and exponential hazard rate

inst/
  COPYRIGHTS                 copyright and licence notes
  examples/                  worked design scripts
  validation/                validation dossier, results, log and scripts

tests/
  tests.R                    numerical tests
  api.R                      stable interface test
  api-reference.txt          list of functions, arguments and results

vignettes/
  clinss.Rmd                 guide to every module

.github/
  workflows/
    R-CMD-check.yaml         CI: build + check on Windows and Ubuntu
```

## Development workflow

```sh
# In R (after every edit to a source file):
roxygen2::roxygenise()      # regenerate man/ and NAMESPACE

# Repeat the validation (writes validation-results.md)
source("inst/validation/run-validation.R")

# In a terminal (building the vignette needs pandoc, included in RStudio):
R CMD build clinss
R CMD check --as-cran clinss_0.6.1.tar.gz

# Then push:
git add .
git commit -m "Add ..."
git push
```

## Roadmap

| Version | Scope |
|---------|-------|
| 0.1 | Core utilities + continuous endpoints (one, two, paired means), all four hypothesis types |
| 0.2 | Binary endpoints (two proportions: chi-square/z, Farrington-Manning NI, one proportion) |
| 0.3 | Multi-arm multi-stage designs: continuous (Dunnett + SCPRT) and time-to-event (lack-of-benefit and efficacy stopping) |
| 0.4 | Survival endpoints: one hazard rate, logrank tests (proportional and non-proportional hazards), hazard ratio margins, paired data, win ratio |
| 0.5 | Confidence intervals: sample size for a target width (means, proportions, vaccine efficacy, ROC curve, hazard rate) |
| 0.6 | Comprehensive vignette, stable API, full validation dossier |
| 1.0 | CRAN submission |

## Licence and acknowledgements

clinss is distributed under the GNU General Public License version 3
(GPL-3); see `LICENSE.md`.

The time-to-event multi-arm multi-stage module (`R/mams-survival.R`) is
derived from the Stata program **nstage** by Patrick Royston, Daniel J.
Bratton, Babak Choodari-Oskooei, Alexandra Blenkinsop and Friederike M.-S.
Barthel (MRC Clinical Trials Unit at UCL), distributed under the GPL-3. We
thank the authors for making their work openly available. Differences from
the original program are listed at the top of that file and in
`inst/COPYRIGHTS`.
