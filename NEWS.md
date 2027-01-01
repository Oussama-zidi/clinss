# clinss 0.6.1

* The published survival and confidence interval values used in the validation
  were read again in the original books and papers. No sample size, power or
  interval calculated by clinss has changed.
* `ss_paired_survival()` and `power_paired_survival()` accept `followup = 0`
  (no follow-up after the last entry), like the other survival functions.
* Two explanations in the validation files were wrong and are corrected:
    - Chow, Shao and Wang (2008, p. 179): there is no extra factor 2 in the
      formula. The formula gives the total for both groups, but the example
      calls it the size per group.
    - Yamane (1967, p. 155): the book prints 1220, not 1210. Its own formula
      gives 1199.1, so 1200, as in clinss.
* Examples whose source could not be obtained are replaced by examples that can
  be read: non-inferiority logrank test, win ratio, one mean with a known
  standard deviation, two means with unequal variances, and exact interval for
  one proportion.
* New comparisons with complete published tables: Su, Li and Shyr (2014), 324
  sizes; Jung (2008), 24 sizes; O'Neill (1988), 80 sizes. The few differences
  are explained in
  `inst/validation/validation-log.md`.
* `DESCRIPTION` gives the address of the source code and of the issue tracker.

# clinss 0.6.0

* The interface is now stable. `?clinss_api` says what is guaranteed not to
  change and how a function or argument would be removed. `tests/api.R`
  compares the functions, arguments, default values and result components
  with a saved list at every `R CMD check`.
* New vignette, `vignette("clinss")`: conventions, choice of a procedure, and
  examples for every module.
* Validation dossier in `inst/validation/`: scope, risk assessment,
  requirements, traceability of every exported function, results, known
  limits, and instructions to repeat the validation. `run-validation.R`
  recalculates 66 comparisons with reference values.
* New simulation script for means, proportions and multi-arm designs.
* `report()` uses the right words for one mean (reference mean) and paired
  means (pairs), instead of the wording for two groups. For multi-arm designs
  with interim analyses, it says that these change the power slightly.
* New help page for the package, `?clinss`.
* Changed default: `alpha` is now 0.05 instead of 0.025 for superiority tests
  of means and proportions (`ss_two_means()`, `ss_one_mean()`,
  `ss_paired_means()`, `ss_two_proportions()`, `ss_one_proportion()` and the
  matching `power_*()` functions), as in the survival functions. It stays
  0.025 for hypotheses with a margin. Calls that do not give `alpha` return
  smaller sample sizes than before: 86 instead of 101 per group for
  `ss_two_means(5, 10)`. With `sides = 1`, write `alpha = 0.025` to keep the
  earlier result.
* The calculations are unchanged: the same arguments give the same result.

# clinss 0.5.0

* Sample size based on the width of a confidence interval. Each `ss_ci_*()`
  function finds the smallest sample size whose expected interval is no wider
  than `width`; the matching `ci_*()` function returns the expected interval
  for given sample sizes:
  - Means: `ss_ci_one_mean()`, `ss_ci_paired_means()`, `ss_ci_two_means()`
    (pooled or Welch), `ss_ci_stratified_mean()`.
  - Proportions: `ss_ci_one_proportion()` (5 methods),
    `ss_ci_stratified_proportion()`, `ss_ci_two_proportions()` (7 methods),
    `ss_ci_ratio_proportions()` (5 methods), `ss_ci_paired_proportions()`
    (5 methods).
  - Vaccine efficacy: `ss_ci_ve_cohort()` and `ss_ci_ve_case_control()`. The
    default method gives the same sizes as the World Health Organization
    calculator (2021).
  - Diagnostic and survival: `ss_ci_auc()` and `ss_ci_hazard()`.
* `width` is always the full width (upper minus lower limit) for two-sided
  intervals, and the distance from the estimate to the limit for one-sided
  limits.
* `clinss_result` objects from these functions carry `conf_level`, `interval`,
  `width_target`, `width_achieved` and `ci` instead of the power fields.

# clinss 0.4.0

* Survival endpoints. Each `ss_*()` function has a matching `power_*()`
  function and reports the expected number of events:
  - `ss_one_hazard()`: one exponential hazard rate against a reference value.
  - `ss_logrank()`: logrank test under proportional hazards, with the
    Schoenfeld, Freedman or Rubinstein formula, from accrual and follow-up
    times or from event probabilities.
  - `ss_logrank_lachin()`: Lachin and Foulkes method, with non-uniform accrual
    and loss to follow-up in each group.
  - `ss_logrank_lakatos()`: Lakatos method for non-proportional hazards, with
    loss, drop-in, non-compliance and non-uniform accrual.
  - `ss_cox()`: superiority, non-inferiority, superiority by a margin and
    equivalence on the hazard ratio scale.
  - `ss_logrank_ni()`: non-inferiority logrank test.
  - `ss_paired_survival()`: paired logrank and paired Kaplan-Meier tests.
  - `ss_win_ratio()`: win ratio for a composite endpoint, with or without
    strata.
* Helpers: `hazard_rate()`, `event_probability()` and
  `frailty_correlation()`.
* `report()` now says "pairs" instead of "participants" when the enrolled size
  of a paired design is inflated for dropout.
* Roadmap revised: 0.5 confidence intervals; 0.6 vignette, stable API and
  validation dossier; 1.0 CRAN submission.

# clinss 0.3.0

* Multi-arm multi-stage (MAMS) designs, continuous endpoint (Wu, Li and Zhu
  2023, Statistics in Medicine):
  - `ss_mams_means()` / `power_mams_means()`: fixed-sample size and least
    favourable configuration power, with strong control of the one-sided
    family-wise error rate via a Dunnett critical value. Effects on the
    standardised scale or as raw mean differences with `sd`; unequal
    allocation (evaluated at exact integer arm sizes) and dropout inflation.
  - `mams_critical_value()`: one-sided Dunnett critical value.
  - `mams_boundaries()`: sequential conditional probability ratio test
    (SCPRT) futility and efficacy boundaries for 2 to 10 equally spaced
    looks.
* Multi-arm multi-stage designs, time-to-event outcome (Royston et al. 2011,
  Trials; Bratton et al. 2015; Blenkinsop and Choodari-Oskooei 2019):
  - `ss_mams_survival()`: stage-wise control-arm events, critical hazard
    ratios, stage durations, cumulative patients and events, pairwise error
    rate and power, familywise error rate by simulation, probabilities of k
    arms passing each stage. Supports an intermediate outcome at interim
    analyses and a definitive outcome at the final analysis, arm dropping,
    unequal allocation, early stop of recruitment, efficacy boundaries
    (Haybittle-Peto, O'Brien-Fleming type, custom), non-binding
    boundaries and a search for the final-stage alpha controlling the FWER.
  - Derived from the GPL-3 Stata program nstage (version 5.0.0), whose
    authors are credited in `DESCRIPTION` and `inst/COPYRIGHTS`.
    `method = "classic"` reproduces the published designs of the original
    method exactly.
  - Corrections with respect to the original program: the event search
    reaches the stage power when the target hazard ratio exceeds 1; arms
    stopping for efficacy are counted once in the arms-passing
    probabilities; the efficacy critical hazard ratio is anchored on the
    null hazard ratio.
* Licence changed from MIT to GPL-3, as required for distributing code
  derived from a GPL-3 program.
* New dependency: `mvtnorm` (multivariate normal probabilities).
* `clinss_result` objects can carry `tables` (boundaries, stage-wise design)
  shown by `print()` and `summary()`; `summary()` now prints vector-valued
  assumptions; `report()` has wording for both MAMS endpoints.
* Validation: see `inst/validation/validation-log.md`.

# clinss 0.2.0

* Binary endpoints:
  - `ss_two_proportions()` / `power_two_proportions()`: difference of two
    independent proportions. Superiority uses the pooled z-test (uncorrected
    chi-square); non-inferiority, superiority by a margin, and equivalence
    use the Farrington-Manning score test with the closed-form restricted
    MLE null variance (Farrington & Manning 1990).
  - `ss_one_proportion()` / `power_one_proportion()`: one proportion against
    a reference value, exact binomial test (default) or z approximation,
    all four hypothesis types.
* `clinss_result` objects gained an `endpoint` field; `report()` now
  produces endpoint-specific protocol wording for proportions.
* Validation: the FM restricted MLE closed form is tested against direct
  numerical maximization of the restricted likelihood; superiority powers
  are cross-validated against `stats::power.prop.test()`; exact-test
  rejection thresholds are cross-validated against `stats::binom.test()`;
  operating characteristics confirmed by Monte Carlo simulation (see
  `inst/validation/validation-log.md`).

# clinss 0.1.0

* Initial release: core utilities (normal quantiles, dropout and allocation
  adjustments, validation, rich result objects, protocol text via report()).
* Continuous endpoints: ss_two_means(), ss_one_mean(), ss_paired_means(),
  each supporting superiority, non-inferiority, superiority by a margin, and
  equivalence (TOST), with exact noncentral-t or normal-approximation
  calculations, unequal allocation, and dropout inflation.
* All procedures validated against stats::power.t.test() and closed-form
  published formulas (Julious 2004; Chow, Shao & Wang 2008).
