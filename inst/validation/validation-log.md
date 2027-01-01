# clinss validation log

Each entry records how a procedure was validated. Tests enforcing these
comparisons run on every `R CMD check` (see `tests/tests.R`).

## ss_two_means / power_two_means (v0.1.0)

Formulas: Julious (2004), Stat Med 23:1921-1986, Sections 2, 4, 6;
Chow, Shao & Wang (2008), Chapter 3.

| Scenario | Independent benchmark | Result |
|---|---|---|
| Superiority, t-test, effect 5, SD 10, alpha 0.05 two-sided, power 0.90 | `stats::power.t.test` (n = 85.03, round up) and Julious (2004) worked value of 86/group | 86/group, agreement |
| Power at n = 10..400 grid | `stats::power.t.test(strict = TRUE)` | agreement < 1e-6 |
| Superiority, z-test | closed form (1+1/r) s^2 (z_a + z_b)^2 / d^2 | exact match (85/group) |
| Unequal allocation r = 2 | same closed form | exact match |
| Non-inferiority, z-test, margin 10, SD 20 | closed form with shifted effect (Julious Sec. 4) | exact match |
| Superiority by margin m | equals superiority with effect - m (one-sided) | exact match |
| Equivalence (TOST), effect 0, z-test | closed form with z_{1-beta/2} (Julious Sec. 6) | exact match |
| TOST properties | power symmetric in sign of effect; power at boundary <= alpha | verified |
| Smallest-n property | power(n) >= target, power(n-1) < target | verified |

## ss_one_mean / ss_paired_means (v0.1.0)

| Scenario | Independent benchmark | Result |
|---|---|---|
| One mean, t-test | `stats::power.t.test(type = "one.sample")` | agreement |
| Paired means, t-test | `stats::power.t.test(type = "paired")` | agreement |

## Notes

- Our two-sided powers include both rejection tails (exact); this matches
  `power.t.test(strict = TRUE)`. The difference from `strict = FALSE` is
  negligible at all practical powers.

## ss_two_proportions / power_two_proportions (v0.2.0)

Formulas: Farrington & Manning (1990), Stat Med 9:1447-1454; Fleiss, Levin
& Paik (2003), Ch. 4; Chow, Shao & Wang (2008), Ch. 4.

| Scenario | Independent benchmark | Result |
|---|---|---|
| Superiority, pooled z-test, power grid over (p1, p2, n) | `stats::power.prop.test(strict = TRUE)` | agreement < 1e-6 |
| Superiority sample size (0.60 vs 0.40, 90% power) | `stats::power.prop.test(strict = TRUE)` | agreement |
| FM restricted MLE closed-form cubic, 50 random scenarios | direct numerical maximization of the restricted binomial likelihood (`stats::optimize`) | max abs. difference < 1e-6; constraint p1t - p2t = d0 holds to 1e-10 |
| FM restricted MLE at d0 = 0 | pooled proportion (n1 p1 + n2 p2)/(n1 + n2) | exact match |
| Non-inferiority smallest-n property | power(n) >= target, power(n-1) < target | verified |
| Equivalence | power symmetric in sign of the true difference; power at the margin boundary <= alpha | verified |

Monte Carlo simulation (40,000 replicates per condition, seed 2026,
performed at release; script not shipped in tests due to runtime):

| Design | n/group (clinss) | Nominal power | Empirical power (MC SE) | Empirical T1E at boundary (nominal 0.025) |
|---|---|---|---|---|
| p1 = p2 = 0.85, margin 0.10, alpha 0.025 | 276 | 0.900 | 0.9048 (0.0015) | 0.0260 |
| p1 = 0.70, p2 = 0.65, margin 0.15, alpha 0.025 | 86 | 0.802 | 0.7986 (0.0020) | 0.0261 |

The slight liberality of the FM score test in finite samples (~0.026 vs
0.025) is a documented property of the asymptotic score test, not an
implementation artefact.

## ss_one_proportion / power_one_proportion (v0.2.0)

| Scenario | Independent benchmark | Result |
|---|---|---|
| Exact test rejection threshold | `stats::binom.test` p-values: threshold k rejects (p <= alpha), k - 1 does not | verified |
| Exact achieved power | direct binomial tail sum `pbinom(k - 1, n, p, lower.tail = FALSE)` | exact match |
| Exact first-n property | power(m) < target for every m < n | verified exhaustively |
| z-test sample size | closed form (z_a sqrt(p0 q0) + z_b sqrt(p q))^2 / (p - p0)^2 | exact match |

Note: exact binomial power is a non-monotone step function of n
("sawtooth"); the returned n is the smallest reaching the target, which is
standard for exact procedures and documented in the help page.

## ss_mams_means / power_mams_means / mams_critical_value / mams_boundaries (v0.3.0)

Formulas: Wu J, Li Y, Zhu L (2023). Group sequential multi-arm multi-stage
trial design with treatment selection. Statistics in Medicine 42:1480-1491.
doi:10.1002/sim.9682. Fixed-sample size from the least favourable
configuration power (Eq. 4, standardised form of Remark 2); Dunnett critical
value from Eq. 3; SCPRT futility and efficacy boundaries from Eq. 7 and 8 with
the balanced-information boundary coefficient of Table 1.

Design note. The K treatment-vs-control z-statistics are equicorrelated with
common correlation rho = r / (1 + r). Each K-dimensional multivariate normal
probability therefore reduces to a one-dimensional integral over the shared
latent factor, evaluated with stats::integrate(), which is fast and
deterministic.

Checks enforced on every R CMD check (see tests/tests.R):

1. Dunnett critical values match the published values to three decimals:
   K = 2 -> 1.916, K = 3 -> 2.062, K = 4 -> 2.161 (one-sided alpha = 0.05).

2. Fixed-sample per-arm sizes match the reference Size() output:
   K = 3 -> 79 per arm (316 total); K = 4 -> 84 per arm (420 total),
   for delta1 = 0.545, delta0 = 0.178, power 0.90, r = 1.

3. All 24 rows of Wu et al. Table 4 (maximum total N over K = 2, 3, 4 and
   several effect sizes) are reproduced exactly.

4. SCPRT boundaries reproduce Table 2. For K = 4, J = 3, balanced looks:
   lower (-0.630, 0.437, 2.161), upper (3.126, 3.092, 2.161).
   The TAILoR two-stage redesign of Section 6 is reproduced:
   lower (0.006, 2.062), upper (2.911, 2.062).

5. The solved size brackets the target: power(n) >= target > power(n - 1).

Monte Carlo confirmation (40,000 replicates, standardised data, known
variance, higher-mean-is-better one-sided test):

  Setting (delta1 = 0.545, delta0 = 0.178)     analytic   empirical
  K = 2, n/arm = 71                             0.9008     0.9042
  K = 3, n/arm = 79                             0.9031     0.9034
  K = 4, n/arm = 84                             0.9025     0.9026

  Empirical FWER under the global null at the Table-4 sizes:
  K = 2 -> 0.0494, K = 3 -> 0.0492, K = 4 -> 0.0473 (nominal 0.05).

The analytic LFC power agrees with simulation to within Monte Carlo error, and
the empirical family-wise error rate is controlled at the nominal level.

### Reference audit (v0.3.0)

Each of the six references behind the MAMS design was audited with independent
computation. Tests enforce the checks marked (T); the multivariate normal
cross-checks used the Genz and Bretz algorithm (package mvtnorm), the
computational method cited by Wu et al.

Dunnett (1955). Critical values agree with an independent Genz-Bretz
computation over K = 2 to 6 and correlations 1/3, 1/2, 2/3 to within that
algorithm's tolerance. K = 1 reduces exactly to qnorm(1 - alpha) (T). The
equicorrelation r / (1 + r) was confirmed empirically from raw simulated
data at r = 0.5, 1, 2. The value c_alpha(K = 4) = 2.16033 gives a familywise
error of 0.950000 to six decimals; the figure 2.161 quoted in Wu et al. is a
rounding (familywise coverage 0.950077). The module implements the known
variance (infinite degrees of freedom) case, consistent with the z-test
formulation of Wu et al.; Dunnett's finite-df multivariate t is out of scope.

Horn and Vollandt (1998). The implemented power is the least favourable
configuration selection power. Its position in the power taxonomy was
verified: selection power <= per-comparison power <= disjunctive power, and
the selection power converges to the per-comparison power as delta0 tends to
minus infinity (T).

Kieser (2020). The K = 1 limit of the power inversion reproduces the unified
noncentrality framework n = (1 + 1/r)((z_{1-alpha} + z_{1-beta}) / delta)^2
exactly (T). Dropout inflation ceiling(n / (1 - d)) reproduces all twelve
published (evaluable, enrolled) pairs of an independent worked example at
20% dropout.

Wu, Li and Zhu (2023). Previously validated in full: all 24 rows of Table 4,
the Table 2 boundaries, and the Section 6 TAILoR redesign (T). The power
equation (Eq. 4) was additionally cross-checked in its literal contrast
matrix form against Genz-Bretz integration at six settings including unequal
allocation; agreement is about 1e-7. Six further published power values of
an independent worked example (K = 3, allocation 2:1:1:1, alpha = 0.025)
reproduce to five decimals at the exact integer allocations (T).

Xiong (1995) and Xiong, Tan and Boyett (2003). All nine balanced-information
boundary coefficients (J = 2 to 10) were re-derived from the defining
property, maximum conditional probability of discordance 0.02, by numerical
recursion of the conditional Brownian bridge; solved values match the stored
table to three decimals, and the J = 2 coefficient has the exact closed form
qnorm(0.98)^2 / 2 = 2.10894 (T). The maximum unconditional discordance at
these coefficients is 0.0054, matching the figure quoted by Wu et al. Final
look boundaries collapse to c_alpha, as required by the boundary equations at
information time 1 (T).

Refinement introduced by the audit: power_mams_means() gained an n_treat
argument for exact integer allocations (correlation n_t / (n_0 + n_t),
information 1 / (1/n_0 + 1/n_t)), and the sample size search now evaluates
every candidate at its exact integer allocation, recomputing the critical
value when the realized correlation departs from the nominal ratio. Achieved
power therefore always refers to the exact design returned. The search finds
the minimal patient-level design; enrolment stepped in whole allocation
blocks (as in that worked example, which steps 2:1:1:1) can be one block
larger and is verifiable directly through n_treat.

## ss_mams_survival (v0.3.0)

Methods: Royston P, Barthel FM-S, Parmar MKB, Choodari-Oskooei B, Isham V
(2011), Trials 12:81; Barthel, Royston and Parmar (2009), Stata Journal
9:505-523; Bratton, Choodari-Oskooei and Royston (2015), Stata Journal
15:350-368; Blenkinsop and Choodari-Oskooei (2019), Stata Journal 19:782-802.
The module is derived from the GPL-3 Stata program nstage, version 5.0.0
(see inst/COPYRIGHTS).

Two algorithms are available. `method = "classic"` computes critical hazard
ratios with the null variance (1 + 1/r) / e of the original method (program
versions up to 4); `method = "updated"` (default) uses 1/e + 1/e*, the
version 5 algorithm, which its documentation describes as giving more
accurate error rates and slightly larger designs. The two differ only in this
variance; all published designs below were produced by versions 1 to 4 and
are therefore compared with `method = "classic"`.

### Published designs (T = enforced in tests/tests.R)

| Source | Design | What is compared | Result |
|---|---|---|---|
| Bratton et al. 2015, Section 3.4 | 6 arms, 4 stages, arms (6, 5, 3, 2), I != D, ratio 0.5 | control and total events, total and control patients, critical HR, stage lengths and times, stage power | all identical to printed values (T) |
| same | same | pairwise alpha 0.0118, pairwise power 0.833 | 0.0118, 0.833 (T) |
| same | same | maximum FWER 0.1030 (simulated) | 0.1033 and 0.1035 with 250,000 simulations (two seeds), within Monte Carlo error (T, 100,000) |
| same, Section 3.5 | same | probabilities of k of 5 arms passing each stage | all 24 values within 0.002 with 250,000 simulations (T, 100,000 simulations, tolerance 0.007) |
| Blenkinsop and Choodari-Oskooei 2019, Section 4 | 6 arms, 4 stages, arms (6, 6, 6, 6), I != D | events, patients, critical HR, lengths, times, stage power | all identical to printed values (T) |
| Royston et al. 2011, Table 4 | six two-arm, three-stage designs, accrual 250 and 500 per year | control-arm events and patients | all 36 values identical (T) |
| same | same | critical HR | within 0.001 (paper rounding and program version) |

### Independent checks

* Event model: at the published stage times of Bratton et al. (2015), the
  accrual and exponential event model gives exactly 113.00 and 216.00
  control-arm events and 88.08 events per experimental arm (printed: 89 after
  the program's integer rounding).
* Familywise error rate: for designs with identical I and D outcomes and
  binding boundaries, the FWER equals an inclusion-exclusion sum over arm
  subsets of multivariate normal orthant probabilities (dimension up to
  K x J). Simulated and exact values: 0.0398 and 0.0398 (K = 2, ratio 1);
  0.0591 and 0.0590 (K = 3, ratio 0.5), with 1,000,000 simulations (T, with
  200,000 simulations and a 4 SE tolerance).
* Regression against the R translation of version 5.0.0 before refactoring:
  identical designs (events, patients, times, critical HR, stage power) and
  identical simulated FWER with the same seed, for 20 scenarios covering
  every option (I = D and I != D, one to five stages, two to six arms,
  allocation ratios 0.5, 1 and 2, accrual stop, efficacy boundaries hp, obf
  and custom with and without simultaneous stopping, non-binding
  boundaries, FWER control). Pairwise rates agree to about 1e-6 (the
  Genz-Bretz algorithm is randomised).

### Deliberate differences from the original program

1. Event search when hr1 > hr0. The original compared the power z-value with
   its target after multiplying both by the direction sign and stepped the
   events by that sign. When hr1 > hr0 this stopped one event below the
   minimal design, so stage powers fell short of their targets (for example
   0.947 instead of 0.95). The power z-value increases with events in both
   directions, so clinss adds events while below target, or removes them
   while the target is still met. Designs with hr1 < hr0 are unchanged.
2. Arms passing each stage under efficacy stopping. The original counted an
   arm stopped for efficacy twice, so the probabilities of k arms passing a
   stage summed to less than 1 (for example 0.9974). clinss counts each such
   arm once, from the stage at which it stopped; rows now sum to 1. The FWER
   and pairwise error rate are unaffected.
3. Efficacy critical hazard ratio. The original displayed
   exp(log(hr1) + z_E x SE), anchored on the alternative hazard ratio, while
   the lack-of-benefit critical HR and the simulated efficacy rule (p-value
   below E under the null) are anchored on hr0. clinss reports
   exp(log(hr0) + z_E x SE), consistent with the rule used for the error
   rates. The published value 0.439 for Blenkinsop and Choodari-Oskooei
   (2019) is reproduced by the hr1-anchored formula (T).

Not included: simulated between-stage correlations (simcorr), and therefore
efficacy boundaries when the I and D outcomes differ.

## Survival endpoints (v0.4.0)

The published values were read in the original publications in version 0.6.1;
see the last section.

| Procedure | Published design | Published | clinss |
|---|---|---|---|
| ss_one_hazard | Jung (2013): hazards 0.462 vs 0.693, one-sided 0.10, power 0.90 | 77 participants | power 0.902 at 77 |
| ss_logrank, Freedman | Wu (2018, pp. 75-76): survival 0.6 vs 0.5 at 3 years, accrual 5, follow-up 3 | 576 in total | 576 |
| ss_logrank, Rubinstein | Wu (2018, p. 73), same design | 571 in total | 570 |
| ss_logrank, Schoenfeld | Wu (2018, p. 73), same design | 567 in total | 566 |
| ss_logrank, Freedman | Machin et al. (1997, p. 180): survival 0.25 vs 0.50 | 62 per group | 62 |
| ss_logrank, Freedman | Fayers and Machin (2016, p. 297): survival 0.65 vs 0.75 | 660 in total | 660 |
| ss_logrank_lachin | Lachin and Foulkes (1986): hazards 0.2 vs 0.3, accrual 3, follow-up 2 | power 0.90 at 378 | 0.9012 |
| ss_logrank_lakatos | Lakatos (1988): hazards 0.5 vs 1, losses, drop-in and non-compliance | 139 in total | power 0.9018 at 139 |
| ss_cox | Chow, Shao and Wang (2008, p. 179), superiority by a margin | about 200 in total (1) | 200 in total |
| ss_cox | same source, equivalence | about 171 in total (1) | 172 in total |
| ss_logrank_ni | Jung (2013), formula 11.3 integrated numerically: margin 1.3, hazard 0.0446 | 499 events, 1889 in total | 499 events, 1890 |
| ss_paired_survival, logrank | Jung (2008, p. 3360): without and with loss | 106 and 121 pairs (2) | 107 and 122 pairs |
| ss_paired_survival, km | Su, Li and Shyr (2014, Table B.2) | 37 pairs | 37 pairs |
| ss_win_ratio | O'Donnell (2023), vignette of the WRestimates package: win ratio 1.25, 10% ties | 1376 in total; power 0.789 at 1000 | 1376; 0.7893 |

(1) The book calls these sizes "per treatment group", but its formula gives the
total for both groups; see the last section.
(2) Power is just below 0.90 at the published sizes; clinss always returns a
size that reaches the target.

Differences of one participant come from rounding: clinss uses whole numbers
in both groups.

Notes on the methods:

- Lakatos: the hazard ratio of each interval uses the hazard rates, not the
  interval probabilities, so results depend little on the number of
  intervals. Event probabilities agree with the closed form under
  proportional hazards.
- Non-inferiority logrank: the null and alternative variances follow from the
  share of events in each group, p = HR n1 / (HR n1 + n2).
- Paired survival: the covariance within pairs is integrated on a grid after
  a change of variables that removes the singularity of the positive stable
  model. With theta close to 1, power equals that of two separate groups.
- Paired Kaplan-Meier test: the difference between the curves is weighted by
  the administrative censoring distribution. This weight reproduces the
  published size.

Monte Carlo confirmation (`inst/validation/simulations-survival.R`, seed
2026, 10,000 replicates, 5,000 for paired designs):

| Design | Calculated power | Simulated (SE) |
|---|---|---|
| One hazard rate, 77 participants | 0.9023 | 0.9194 (0.0027) |
| Logrank, Schoenfeld | 0.9012 | 0.8948 (0.0031) |
| Logrank, Freedman | 0.9018 | 0.9141 (0.0028) |
| Logrank, Rubinstein | 0.9026 | 0.9093 (0.0029) |
| Logrank, Lachin-Foulkes, 5% yearly loss | 0.9011 | 0.9057 (0.0029) |
| Logrank, delayed effect (Lakatos) | 0.9008 | 0.9024 (0.0030) |
| Non-inferiority logrank | 0.9006 | 0.9028 (0.0030) |
| Non-inferiority logrank, type I error (nominal 0.025) | 0.0250 | 0.0234 (0.0015) |
| Paired logrank, 75 pairs | 0.9036 | 0.9396 (0.0034) |
| Paired logrank, 771 pairs | 0.9002 | 0.9032 (0.0042) |
| Paired Kaplan-Meier, 61 pairs | 0.9018 | 0.9058 (0.0041) |
| Paired Kaplan-Meier, 722 pairs | 0.9003 | 0.9046 (0.0042) |
| Win ratio | 0.9000 | 0.9049 (0.0029) |

The formulas are large-sample approximations. They are slightly conservative
for the paired logrank test and for one hazard rate when there are fewer than
about 100 participants or pairs, and the gap closes as the design grows.

## Confidence intervals (v0.5.0)

The published values were read in the original publications in version 0.6.1;
see the last section.

| Procedure | Published result | Published | clinss |
|---|---|---|---|
| ss_ci_one_mean | Moore and McCabe (1999): SD 3 known, half-width 2 | 9 | 9 |
| ss_ci_one_mean | same source, half-width 3 | 4 | 4 |
| ss_ci_one_mean | Illowsky and Dean (2023, Example 8.7): SD 15 known, half-width 2 | 217 | 217 |
| ci_two_means | Moore and McCabe (1999, p. 544): unequal variances, 21 and 23 pupils | 1.2 to 18.7 | 1.24 to 18.68 |
| ci_two_means | Zar (1984): 6 and 7 participants, pooled SD 0.7206 | half-width 0.88 | 0.882 |
| ss_ci_stratified_mean | Yamane (1967): three strata, 99.73%, half-width 3 | 432 | 433 (1) |
| ss_ci_stratified_proportion | Yamane (1967): three strata, 99.73%, half-width 0.03 | 1200 (2) | 1200 |
| ci_one_proportion, exact | NIST handbook, section 7.2.4.1: 4 of 20, 90% | 0.071354 to 0.401029 | same |
| ss_ci_one_proportion, Wilson with correction | Newcombe (1998): 1/29 | 29 | 29 |
| ss_ci_one_proportion, exact | Lachin (2000): no event, upper limit 0.01 | 299 | 299 |
| ci_two_proportions, Newcombe | Newcombe (1998): 9/10 vs 3/10 | 0.1705 to 0.8090 | same |
| ci_two_proportions, Miettinen-Nurminen | same data | 0.1700 to 0.8406 | same |
| ci_two_proportions, Gart-Nam | Gart and Nam (1990): 7/25 vs 2/25 | width 0.428 | 0.4281 |
| ci_ratio_proportions, Farrington-Manning | Gart and Nam (1988): 6/10 vs 6/20 | 0.84 to 4.59 | same |
| ci_ratio_proportions, Gart-Nam | same data | 0.82 to 4.95 | same |
| ci_ratio_proportions, logarithm + 1/2 | same data | 0.88 to 4.32 | 0.8835 to 4.3145 |
| ci_ratio_proportions, logarithm | Katz et al. (1978), lower limit | 0.97 | 0.974 |
| ci_paired_proportions, Newcombe | Newcombe (1998), paired data | width 0.273 | 0.27305 |
| ci_paired_proportions, Wald | same, without and with correction | widths 0.2716 and 0.3116 | same |
| ci_paired_proportions, Agresti-Min | Agresti and Min (2005) | width about 0.22 | 0.2195 |
| ci_paired_proportions, Bonett-Price | Bonett and Price (2012) | width 0.163 | 0.1625 |
| ss_ci_ve_cohort | O'Neill (1988): efficacy 0.8, attack rate 0.005, width 0.24 | 14224 per group | 14224 |
| ss_ci_ve_case_control | O'Neill (1988): efficacy 0.8, coverage 0.2, width 0.24, 4 controls | 280 cases | 281 (3) |
| ss_ci_hazard | Nelson (1982): 90% upper limit | 10 events | 10 |

(1) Stratum sizes are rounded up, which can add up to one participant per
stratum. (2) The book prints 1220, but its own formula gives 1199.1; see the
last section. (3) At 280 cases the width is just above 0.24.

Independent implementations, checked on every `R CMD check`: `t.test()`,
`binom.test()`, `prop.test()`, the formulas read from the World Health
Organization workbook (90 designs, exact match), and the test equations that
define the score limits.

Monte Carlo confirmation (`inst/validation/simulations-ci.R`, seed 2026,
4,000 replicates per row, 95% intervals; standard error of the coverage about
0.0035). The width ratio is the average simulated width over the target.

| Procedure | Total n | Coverage | Width ratio |
|---|---|---|---|
| One mean | 123 | 0.943 | 0.997 |
| Two means, Welch | 194 | 0.951 | 0.993 |
| Stratified mean | 328 | 0.949 | 0.999 |
| One proportion, exact | 264 | 0.968 | 0.998 |
| One proportion, wilson | 245 | 0.954 | 0.995 |
| One proportion, wald | 246 | 0.938 | 0.996 |
| Difference of proportions, newcombe | 166 | 0.948 | 0.993 |
| Difference of proportions, mn | 170 | 0.946 | 0.990 |
| Difference of proportions, fm | 168 | 0.950 | 0.993 |
| Difference of proportions, gn | 170 | 0.948 | 0.988 |
| Difference of proportions, wald | 166 | 0.949 | 0.992 |
| Vaccine efficacy, cohort, log | 6068 | 0.950 | 1.006 |
| Vaccine efficacy, cohort, log_half | 6100 | 0.955 | 1.006 |
| Vaccine efficacy, cohort, mn | 6010 | 0.947 | 1.001 |
| Vaccine efficacy, cohort, fm | 6008 | 0.950 | 1.009 |
| Vaccine efficacy, cohort, gn | 6006 | 0.946 | 1.005 |
| Vaccine efficacy, case-control, log | 822 | 0.949 | 1.007 |
| Vaccine efficacy, case-control, log_half | 825 | 0.952 | 1.004 |
| Vaccine efficacy, case-control, mn | 819 | 0.952 | 1.007 |
| Vaccine efficacy, case-control, fm | 819 | 0.952 | 1.006 |
| Paired proportions, newcombe | 198 | 0.953 | 0.997 |
| Paired proportions, agresti_min | 198 | 0.945 | 0.994 |
| Paired proportions, bonett_price | 201 | 0.958 | 0.995 |
| Area under the ROC curve | 302 | 0.950 | 0.996 |
| Hazard rate, fixed number of events | 96 | 0.942 | 1.010 |

The exact interval for one proportion covers more than 95% and the Wald
interval less than 95%, as expected from the literature.

## Full validation run (v0.6.0)

`run-validation.R` recalculates the reference values of all modules and
writes `validation-results.md`: 66 comparisons, all within the accepted
difference. The scope, methods and limits are described in
`validation-dossier.md`.

The simulations of v0.1 to v0.3 were repeated with a script that is now
shipped (`simulations-means-proportions.R`, seed 2026, 20,000 replicates,
40,000 for multi-arm designs):

| Design | Calculated | Simulated (SE) |
|---|---|---|
| Two means, superiority | 0.9032 | 0.9035 (0.0021) |
| Two means, superiority, type I error | 0.0500 | 0.0533 (0.0016) |
| Two means, non-inferiority, ratio 2 | 0.9014 | 0.9029 (0.0021) |
| Two means, non-inferiority, ratio 2, type I error | 0.0250 | 0.0246 (0.0011) |
| Two means, equivalence | 0.8029 | 0.8035 (0.0028) |
| Two means, equivalence, type I error | 0.0500 | 0.0481 (0.0015) |
| One mean, superiority | 0.9000 | 0.9012 (0.0021) |
| Paired means, superiority | 0.9016 | 0.8988 (0.0021) |
| Two proportions, superiority | 0.9017 | 0.9069 (0.0021) |
| Two proportions, superiority, type I error | 0.0500 | 0.0511 (0.0016) |
| Two proportions, non-inferiority | 0.9003 | 0.9022 (0.0021) |
| Two proportions, non-inferiority, type I error | 0.0250 | 0.0244 (0.0011) |
| One proportion, exact test | 0.8064 | 0.8025 (0.0028) |
| One proportion, exact test, type I error (at most 0.05) | 0.0500 | 0.0411 (0.0014) |
| Multi-arm, 3 treatments, 1 stage(s) | 0.9031 | 0.9018 (0.0015) |
| Multi-arm, 3 treatments, 1 stage(s), familywise error | 0.0500 | 0.0506 (0.0011) |
| Multi-arm, 3 treatments, 2 stage(s) | 0.9031 | 0.8924 (0.0015) |
| Multi-arm, 3 treatments, 2 stage(s), familywise error | 0.0500 | 0.0520 (0.0011) |
| Multi-arm, 3 treatments, 3 stage(s) | 0.9031 | 0.8902 (0.0016) |
| Multi-arm, 3 treatments, 3 stage(s), familywise error | 0.0500 | 0.0510 (0.0011) |

For multi-arm designs, the calculated power is that of the fixed-sample
design. With one or two interim analyses the simulated power is about one
point lower (0.89 instead of 0.90), because a few effective treatments are
dropped early. The familywise error stays close to 0.05. `report()` now says
that interim analyses change the power slightly.

Changes to the text of `report()` in this version: one-sample and paired
designs are described with their own words (reference mean, pairs) instead of
the wording for two groups.

Default value changed in this version: `alpha` is 0.05 instead of 0.025 for
superiority tests of means and proportions. It stays 0.025 for hypotheses with
a margin. The calculations are unchanged; block 56 of `tests/tests.R` checks the
new default.

## Checks against original publications (v0.6.1)

The maintainer read the published survival and confidence interval values in
the original books and papers. All agreed with the values above, apart from
the corrections below.

Chow, Shao and Wang (2008, p. 179). Formulas 7.3.8 and 7.3.9 contain
p1 p2 = 0.5 x 0.5, the shares of the two groups, so n counts both groups
together. They give 200.0 (superiority by a margin) and 171.3 (equivalence).
The example calls these sizes "per treatment group", which would double the
trial. Two checks support the total: Lachin (2000, p. 410) uses the same
formula and calls the result the total number of events; and in 4,000
simulated trials analysed with the Cox model (80% power planned), 100
participants per group gave a power of 0.79 and 200 per group 0.97. Earlier
versions of this log spoke of an extra factor 2 in the formula. That was
wrong: the formula is correct, only the words "per group" are not.

Yamane (1967, p. 155). The book prints n = 1220 and strata of 244, 366 and
610. Its formula is 10000 x 1362.5 / ((10000 x 0.03 / 3)^2 + 1362.5)
= 13625000 / 11362.5 = 1199.1, so 1200, with strata of 240, 360 and 600. The
printed 1220 is a slip in the division. Earlier versions of this log gave the
printed value as 1210 by mistake.

Examples replaced because their source could not be obtained: Jung et al.
(2005), Yu and Ganju (2022), Ostle and Malone (1988, two examples) and Fleiss,
Levin and Paik (2003). The methods are the same. The new examples are in the
tables above. The plan of a real trial also agrees with the non-inferiority
logrank test: Giuliano et al. (2011), margin 1.3, 80% survival at 5 years, 4
years of recruitment and 5 years of follow-up, one-sided 5%, power 90%, planned
about 500 deaths and 1900 participants; clinss gives 499 deaths and 1866
participants.

New comparisons:

| Function | Source | Sizes | Result |
|---|---|---|---|
| ss_paired_survival, logrank | Jung (2008), Table I | 24 | all 24 one pair higher here: the paper rounds down |
| ss_ci_ve_cohort | O'Neill (1988), Tables II and III | 80 | 72 agree; see below |
| ss_ci_ve_case_control | O'Neill (1988), p. 1286, 1 control per case | 336 | 336 |
| ss_logrank, three formulas | Wu (2018), p. 77, 30% in the control group | 626, 656, 698 | 625, 656, 698 |
| ss_logrank, Schoenfeld | Lachin (2000), p. 413 | 222 and 128 | 222 and 128 |

O'Neill uses z = 1.96 and rounds to the nearest whole number; clinss uses the
unrounded 1.959964 and rounds up, so large sizes are up to 0.004% lower here.
With z = 1.96 his formula gives 72 of the 80 printed sizes within one
participant. The other 8 look like printing errors. Four have changed digits
(efficacy 0.8: 12,653 for 12,635 and 4,456 for 4,459; efficacy 0.4: 2,306,604
for 2,306,640 and 1,837,773 for 1,837,733). The other four are the last line of
Table III (relative width 0.1): 22,184 is printed where the formula gives
58,192, although halving the width should multiply the size by about 4.

Su, Li and Shyr (2014), Tables B.1 and B.2: `ss_paired_survival()` was run
for theta 0.3, 0.6 and 0.9, hazards 0.5 against 0.35, 0.30 and 0.25, power
0.80 and 0.90, follow-up 0, 1 and 2, accrual 3, and yearly
loss hazards 0, 0.1 and 0.2.

| Test | Loss hazard | Sizes | Identical | 1 more | 1 fewer |
|---|---|---|---|---|---|
| Kaplan-Meier | 0 | 54 | 54 | 0 | 0 |
| Kaplan-Meier | 0.1 | 54 | 53 | 0 | 1 |
| Kaplan-Meier | 0.2 | 54 | 54 | 0 | 0 |
| Logrank | 0 | 54 | 0 | 54 | 0 |
| Logrank | 0.1 | 54 | 0 | 54 | 0 |
| Logrank | 0.2 | 54 | 54 | 0 | 0 |

The logrank sizes with loss hazards 0 and 0.1 are all one pair lower in the
paper, which is what rounding down instead of up would give. clinss always
rounds up, so that the power target is reached.

Newcombe (1998), Statistics in Medicine 17:857-872, 1 event in 29: the
published score interval with continuity correction, 0.0018 to 0.1963, has
the width 0.1945 used in the test. Newcombe (1998), Statistics in Medicine
17:2635-2650, 50 pairs with 12 and 2 discordant: the published limits 0.0562
to 0.3292 (score, corrected correlation), 0.0642 to 0.3358 (Wald) and 0.0442
to 0.3558 (Wald, corrected) have the widths 0.2730, 0.2716 and 0.3116 used in
the tests.
