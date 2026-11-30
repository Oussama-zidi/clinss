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
