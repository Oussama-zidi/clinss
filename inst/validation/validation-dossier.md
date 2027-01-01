# clinss validation dossier

Package version: 0.6.1

This dossier gives the evidence that `clinss` calculates what it says it
calculates. It is written for a statistician who must decide whether the
package can be used for a clinical trial. The organisation follows the ideas
of the R Validation Hub: purpose, risk, testing, traceability.

| File | Content |
|---|---|
| `validation-dossier.md` | This document |
| `validation-results.md` | 66 comparisons with reference values, written by a script |
| `run-validation.R` | The script that writes `validation-results.md` |
| `validation-log.md` | Detailed history: how each procedure was validated in each version |
| `simulations-means-proportions.R` | Simulations: means, proportions, multi-arm designs with a continuous outcome |
| `simulations-survival.R` | Simulations: survival procedures |
| `simulations-ci.R` | Simulations: coverage and width of the confidence intervals |

The automatic tests are in the `tests` folder of the source package:
`tests.R` (57 numbered blocks) and `api.R` (stable interface).

## 1. Purpose and scope

Intended use: sample size and power calculations at the design stage of a
clinical trial, by a person trained in biostatistics.

In scope: every exported function, listed in section 4.

Out of scope: analysis of trial data, choice of the design assumptions
(effect, standard deviation, event rates, margins), and any use of functions
that are not exported.

## 2. Risk assessment

A wrong sample size leads to a trial that is too small to answer its
question or exposes more participants than needed. The impact is therefore
high for all procedures. The probability of an undetected error depends on
the complexity of the method.

| Module | Complexity | Main risk | How it is reduced |
|---|---|---|---|
| Means | Low | Wrong tail or wrong margin sign | Comparison with functions of the `stats` package, closed forms, simulation |
| Proportions | Medium | Restricted estimates under a margin; steps of the exact power | Direct maximisation of the likelihood, exhaustive search, simulation |
| Multi-arm multi-stage, continuous | High | Critical value, boundaries, unequal arms | All published tables, multivariate normal integration, simulation |
| Multi-arm multi-stage, time-to-event | High | Event model, stage times, error rates | Published designs, exact error rates, comparison with the original program |
| Survival | Medium to high | Event probabilities, variance of the test, direction of the hazard ratio | Published examples, numerical integration, simulation of raw data |
| Confidence intervals | Medium | Limits, definition of the width | Functions of the `stats` package, published limits, test equations, simulated coverage |

## 3. Requirements

| No. | Requirement | Verified by |
|---|---|---|
| R1 | Power and interval limits agree with published values or an independent calculation | `run-validation.R`, `tests.R` |
| R2 | The sample size returned reaches the target, and one participant fewer in group 1 does not. For exact tests of one proportion, it is the first size that reaches the target | `tests.R`, blocks 1, 15, 22, 43, 54 |
| R3 | The power or width reported refers to the whole numbers returned | `tests.R`, blocks 3, 23, 43, 54 |
| R4 | Dropout is applied group by group and rounded up | `tests.R`, blocks 8, 22, 43 |
| R5 | Impossible inputs stop with a message | `tests.R`, blocks 10, 18, 24, 33, 44, 55 |
| R6 | Every result carries its assumptions, method and reference, and gives a protocol text | `tests.R`, blocks 9, 17, 22, 43, 54, 56; `api.R` |
| R7 | The nominal power, type I error and coverage are observed on simulated trials | The three simulation scripts |
| R8 | The interface does not change without notice | `api.R` |

## 4. Traceability

Each exported function is linked to its reference, to the numbered blocks of
`tests/tests.R`, to the lines of `validation-results.md` and to a simulation.
`tests/api.R` fails if an exported function is missing from this dossier.

### Means and proportions

| Functions | Method or source of the example | Tests | Results | Simulation |
|---|---|---|---|---|
| `ss_two_means`, `power_two_means` | Julious (2004); Chow, Shao and Wang (2008) | 1 to 6, 56 | 1 to 3, 6, 7 | yes |
| `ss_one_mean` | Julious (2004); Chow, Shao and Wang (2008) | 7, 56 | 4 | yes |
| `ss_paired_means` | Julious (2004) | 7, 56 | 5 | yes |
| `ss_two_proportions`, `power_two_proportions` | Fleiss, Levin and Paik (2003); Farrington and Manning (1990) | 11 to 14, 56 | 8 to 10 | yes |
| `ss_one_proportion`, `power_one_proportion` | Chow, Shao and Wang (2008); Fleiss, Levin and Paik (2003) | 15, 16, 56, 57 | 11 | yes |

### Multi-arm multi-stage

| Functions | Method or source of the example | Tests | Results | Simulation |
|---|---|---|---|---|
| `ss_mams_means`, `power_mams_means` | Wu, Li and Zhu (2023); Horn and Vollandt (1998) | 20, 22, 23 | 13, 16 | yes |
| `mams_critical_value` | Dunnett (1955); Wu, Li and Zhu (2023) | 19 | 12, 15 | yes |
| `mams_boundaries` | Xiong (1995); Xiong, Tan and Boyett (2003); Wu, Li and Zhu (2023) | 21 | 14 | yes |
| `ss_mams_survival` | Royston et al. (2011); Bratton et al. (2015); Blenkinsop and Choodari-Oskooei (2019) | 25 to 33 | 17 to 20 | error rates against exact values (block 29) |

### Survival

| Functions | Method or source of the example | Tests | Results | Simulation |
|---|---|---|---|---|
| `hazard_rate`, `event_probability` | Exponential model | 34 | 21, 22 | through the designs below |
| `ss_one_hazard`, `power_one_hazard` | Jung (2013) | 35 | 23 | yes |
| `ss_logrank`, `power_logrank` | Schoenfeld (1981); Freedman (1982); Rubinstein et al. (1981) | 36, 43 | 24 to 27, 70, 71 | yes |
| `ss_logrank_lachin`, `power_logrank_lachin` | Lachin and Foulkes (1986) | 37 | 28 | yes |
| `ss_logrank_lakatos`, `power_logrank_lakatos` | Lakatos (1988) | 38 | 29, 30 | yes |
| `ss_cox`, `power_cox` | Schoenfeld (1983); Chow, Shao and Wang (2008) | 39 | 31 to 33 | no: same formula as the logrank test |
| `ss_logrank_ni`, `power_logrank_ni` | Jung et al. (2005); Jung (2013) | 40 | 34 | yes, with type I error |
| `ss_paired_survival`, `power_paired_survival`, `frailty_correlation` | Jung (2008); Su, Li and Shyr (2014) | 41 | 35 to 37, 72 | yes |
| `ss_win_ratio`, `power_win_ratio` | Yu and Ganju (2022); Dong et al. (2018); O'Donnell (2023) | 42 | 38, 67 | yes, without strata |

### Confidence intervals

| Functions | Method or source of the example | Tests | Results | Simulation |
|---|---|---|---|---|
| `ss_ci_one_mean`, `ci_one_mean` | Moore and McCabe (1999); Illowsky and Dean (2023) | 45 | 39, 42 | yes |
| `ss_ci_paired_means`, `ci_paired_means` | Same method on the differences | 45 | 40 | no: same formula as one mean |
| `ss_ci_two_means`, `ci_two_means` | Zar (1984); Moore and McCabe (1999) | 46 | 41, 43, 68 | yes |
| `ss_ci_stratified_mean`, `ci_stratified_mean` | Yamane (1967); Cochran (1977) | 47 | 44 | yes |
| `ss_ci_one_proportion`, `ci_one_proportion` | Clopper and Pearson (1934); Newcombe (1998); NIST handbook | 48 | 45, 46, 69 | yes |
| `ss_ci_stratified_proportion`, `ci_stratified_proportion` | Yamane (1967); Cochran (1977) | 47 | 47 | no: same formula as the stratified mean |
| `ss_ci_two_proportions`, `ci_two_proportions` | Newcombe (1998); Miettinen and Nurminen (1985); Gart and Nam (1990) | 49 | 48 to 52 | yes |
| `ss_ci_ratio_proportions`, `ci_ratio_proportions` | Katz et al. (1978); Gart and Nam (1988) | 50 | 53 to 56 | through vaccine efficacy, cohort |
| `ss_ci_paired_proportions`, `ci_paired_proportions` | Newcombe (1998); Agresti and Min (2005); Bonett and Price (2012) | 51 | 57 to 59 | yes |
| `ss_ci_ve_cohort`, `ci_ve_cohort` | O'Neill (1988); World Health Organization (2021) | 52 | 60, 62 | yes |
| `ss_ci_ve_case_control`, `ci_ve_case_control` | O'Neill (1988); World Health Organization (2021) | 52 | 61, 63, 73 | yes |
| `ss_ci_auc`, `ci_auc` | Hanley and McNeil (1982) | 53 | 64 | yes |
| `ss_ci_hazard`, `ci_hazard` | Nelson (1982) | 53 | 65, 66 | yes |

### Results

| Function | Tests |
|---|---|
| `report`, and the `print`, `summary` and `as.data.frame` methods | 9, 17, 22, 43, 54, 56; `api.R` |

The full citation of each method is in the help page of the function and in
the `reference` component of its result. Sources used only for a worked
example are given by author and year; those not cited in a help page are:

* Giuliano, A.E., et al. (2011). Axillary dissection vs no axillary dissection
  in women with invasive breast cancer and sentinel node metastasis: a
  randomized clinical trial. JAMA, 305, 569-575.
* Illowsky, B., Dean, S. (2023). Introductory Statistics, 2nd edition. OpenStax.
* Lachin, J.M. (2000). Biostatistical Methods: The Assessment of Relative
  Risks. Wiley.
* Moore, D.S., McCabe, G.P. (1999). Introduction to the Practice of
  Statistics, 3rd edition. Freeman.
* NIST/SEMATECH e-Handbook of Statistical Methods, section 7.2.4.1.
* O'Donnell, A. (2023). WRestimates: Sample Size, Power and CI for the Win
  Ratio. R package version 0.1.0.

## 5. Methods and acceptance criteria

1. **Published examples.** Sample sizes must be identical. A difference of
   one participant or event (two for a stratified design) is accepted only
   when the source rounds in another way; section 7 lists each case. Power
   and interval limits must agree within the precision printed in the
   source.
2. **Independent calculation.** The same quantity is calculated in another
   way: a function of the `stats` or `mvtnorm` package, numerical
   integration, direct maximisation, or a closed form. Accepted difference:
   1e-4 for multivariate normal probabilities, 1e-6 or less otherwise.
3. **Properties.** Smallest size, symmetry, limits of the parameters.
4. **Simulation.** Trials are generated from raw data and analysed with the
   matching test. Simulated values must agree with the calculated ones
   within the simulation error, or the difference must be explained by the
   approximation in the published formula (section 7).

## 6. Results

| Evidence | Result for version 0.6.1 |
|---|---|
| Reference values | 73 of 73 comparisons accepted; see `validation-results.md` |
| Automatic tests | All pass |
| Lines of R code run by the tests | 91%; most of the other lines are error messages |
| Simulated power, type I error and coverage | Close to the calculated values; details in `validation-log.md` |

## 7. Known differences and limits

Differences of one with published sizes:

* Logrank (Rubinstein, Schoenfeld): 1 fewer, and non-inferiority logrank: 1
  more, because clinss uses whole numbers in both groups.
* Paired logrank: 1 more, because the power at the published size is just
  below 0.90.
* Lakatos: 140 instead of 139, because both groups have the same size.
  The power at 139 is 0.902.
* Equivalence of hazards: 172 in total instead of 171, because both groups
  have the same size.
* Case-control vaccine efficacy: 281 instead of 280, because the width at 280
  is just above the target.
* Stratified mean: 433 instead of 432, because each stratum is rounded up.

Two books differ from clinss for a known reason, explained in the last section
of `validation-log.md`:

* Chow, Shao and Wang (2008, p. 179) call the sizes 200 and 171 "per treatment
  group", but their formula gives the total for both groups.
* Yamane (1967, p. 155) prints 1220, but the formula on the same page gives
  1200.

Limits of the methods:

* Survival formulas are large-sample approximations. With fewer than about
  100 participants or pairs the true power can differ by a few points
  (paired logrank with 75 pairs: 0.904 calculated, 0.940 simulated).
* Multi-arm designs with interim analyses and a continuous outcome: the
  power is that of the fixed-sample design. In simulations it is about one
  point lower with two or three analyses.
* The score test with a margin can exceed the nominal type I error slightly
  in small samples, as described in the literature.
* The Wald interval for one proportion covers less than its nominal level,
  and the exact interval more.
* The expected width of an interval is reached on average. An individual
  trial can give a wider interval.
* Multi-arm multi-stage designs with a time-to-event outcome use simulation
  for the familywise error rate. Set `seed` to repeat a result.

Origin of the published values:

* The published survival and confidence interval values were read in the
  original publications by the maintainer (version 0.6.1).
* Complete tables were compared for Su, Li and Shyr (2014), Jung (2008) and
  O'Neill (1988).
* The validation was carried out by the developers of the package. It is not
  an independent review.

## 8. How to repeat the validation

```r
# reference values: writes validation-results.md in the current folder
source(system.file("validation", "run-validation.R", package = "clinss"))

# simulations: a few seconds for the first, about one minute for the second,
# less than one minute for the third
source(system.file("validation", "simulations-means-proportions.R",
                   package = "clinss"))
source(system.file("validation", "simulations-survival.R",
                   package = "clinss"))
source(system.file("validation", "simulations-ci.R", package = "clinss"))
```

The automatic tests run with `R CMD check` on the source package. To repeat
them on an installed copy, install it with
`install.packages(..., INSTALL_opts = "--install-tests")` and run
`tools::testInstalledPackage("clinss", types = "tests")`.

Run the validation again on the computer that will be used for the trial, and
keep the new `validation-results.md` with the trial documents.

## 9. Change control

* Each version has a number, an entry in `NEWS.md` and an entry in
  `validation-log.md`.
* From version 0.6.0 the interface is stable; see `?clinss_api`.
* A correction that changes a numerical result is described in both files,
  with the size of the change.
* A new function is accepted only with a primary reference, a test block, a
  line in `run-validation.R` and a line in section 4.

## 10. Review and approval

To be completed by the organisation that uses the package.

| Role | Name | Date | Signature |
|---|---|---|---|
| Statistician who repeated the validation | | | |
| Reviewer | | | |
| Approval for use | | | |
