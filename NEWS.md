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
