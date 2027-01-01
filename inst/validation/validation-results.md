# clinss validation results

Written by `inst/validation/run-validation.R`. Do not edit by hand.

* clinss version: 0.6.1
* R version: 4.6.2
* mvtnorm version: 1.5.0
* Platform: x86_64-pc-linux-gnu
* Date: 2027-01-01
* Comparisons passed: 73 of 73

| No. | Function | Source of the expected value | Expected | clinss | Largest difference | Accepted | Result |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | power_two_means | stats::power.t.test, 12 designs | 12 values | 12 values | 8.9e-16 | 1e-06 | Pass |
| 2 | ss_two_means | Julious (2004), effect 5, SD 10, n per group | 86 | 86 | 0 | 0 | Pass |
| 3 | ss_two_means | stats::power.t.test, effect 3, SD 9 | 143 | 143 | 0 | 0 | Pass |
| 4 | ss_one_mean | stats::power.t.test, one sample | 44 | 44 | 0 | 0 | Pass |
| 5 | ss_paired_means | stats::power.t.test, paired | 56 | 56 | 0 | 0 | Pass |
| 6 | ss_two_means | Closed form, non-inferiority, z-test | 85 | 85 | 0 | 0 | Pass |
| 7 | ss_two_means | Closed form, equivalence, z-test | 69 | 69 | 0 | 0 | Pass |
| 8 | power_two_proportions | stats::power.prop.test, 12 designs | 12 values | 12 values | 3.3e-16 | 1e-06 | Pass |
| 9 | ss_two_proportions | stats::power.prop.test, 0.60 vs 0.40 | 130 | 130 | 0 | 0 | Pass |
| 10 | power_two_proportions | Farrington-Manning with direct maximisation of the likelihood | 0.9003, 0.8022 | 0.9003, 0.8022 | 1.2e-09 | 1e-06 | Pass |
| 11 | power_one_proportion | stats::binom.test on every outcome | 0.8064 | 0.8064 | 5.6e-16 | 1e-10 | Pass |
| 12 | mams_critical_value | Wu et al. (2023), 2, 3 and 4 treatments | 1.916, 2.062, 2.161 | 1.9163, 2.0621, 2.1603 | 0.00067 | 0.001 | Pass |
| 13 | ss_mams_means | Wu et al. (2023), Table 4, 24 total sizes | 24 values | 24 values | 0 | 0 | Pass |
| 14 | mams_boundaries | Wu et al. (2023), Table 2, 6 boundaries | 6 values | 6 values | 0.001 | 0.002 | Pass |
| 15 | mams_critical_value | Familywise error by mvtnorm::pmvnorm | 0.95 | 0.95 | 1.8e-12 | 0.0001 | Pass |
| 16 | power_mams_means | Published worked example, allocation 2:1:1:1 | 0.8075, 0.9012, 0.9519 | 0.8075, 0.9012, 0.9519 | 6.8e-06 | 0.0005 | Pass |
| 17 | ss_mams_survival | Bratton et al. (2015), events and participants | 12 values | 12 values | 0 | 0 | Pass |
| 18 | ss_mams_survival | Bratton et al. (2015), critical hazard ratios | 1, 0.924, 0.886, 0.845 | 1, 0.9236, 0.8856, 0.8448 | 0.00041 | 0.0005 | Pass |
| 19 | ss_mams_survival | Blenkinsop and Choodari-Oskooei (2019), events and participants | 12 values | 12 values | 0 | 0 | Pass |
| 20 | ss_mams_survival | Royston et al. (2011), Table 4, two designs | 12 values | 12 values | 0 | 0 | Pass |
| 21 | hazard_rate | Median 12: log(2) / 12 | 0.0578 | 0.0578 | 0 | 1e-10 | Pass |
| 22 | event_probability | Numerical integration over the entry time | 0.5497 | 0.5497 | 0 | 1e-08 | Pass |
| 23 | power_one_hazard | Jung (2013), 77 participants, power 0.90 | 0.9 | 0.9025 | 0.0025 | 0.005 | Pass |
| 24 | ss_logrank | Wu (2018), totals for Freedman, Rubinstein and Schoenfeld | 576, 571, 567 | 576, 570, 566 | 1 | 1 | Pass |
| 25 | ss_logrank | Machin et al. (1997), Freedman, n per group | 62 | 62 | 0 | 0 | Pass |
| 26 | ss_logrank | Fayers and Machin (2016), Freedman, total | 660 | 660 | 0 | 0 | Pass |
| 27 | power_logrank | Schoenfeld formula written out | 0.799 | 0.799 | 0 | 1e-10 | Pass |
| 28 | power_logrank_lachin | Lachin and Foulkes (1986), 378 participants, power 0.90 | 0.9 | 0.9012 | 0.0012 | 0.005 | Pass |
| 29 | ss_logrank_lakatos | Lakatos (1988), total | 139 | 140 | 1 | 1 | Pass |
| 30 | power_logrank_lakatos | Lakatos (1988), 139 participants | 0.9 | 0.9018 | 0.0018 | 0.005 | Pass |
| 31 | ss_cox | Chow et al. (2008), equivalence, total | 171 | 172 | 1 | 1 | Pass |
| 32 | ss_cox | Chow et al. (2008), superiority by a margin, total | 200 | 200 | 0 | 0 | Pass |
| 33 | power_cox | Schoenfeld logrank power, no margin | 0.4643 | 0.4643 | 0 | 1e-10 | Pass |
| 34 | ss_logrank_ni | Jung (2013), formula 11.3 integrated, events and participants | 499, 1889 | 499, 1890 | 1 | 1 | Pass |
| 35 | ss_paired_survival | Jung (2008), pairs without and with loss | 106, 121 | 107, 122 | 1 | 1 | Pass |
| 36 | ss_paired_survival | Su et al. (2014), Kaplan-Meier test, pairs | 37 | 37 | 0 | 0 | Pass |
| 37 | frailty_correlation | Independence when theta is 1 | 0 | 0.0001 | 0.0001 | 0.001 | Pass |
| 38 | power_win_ratio | O'Donnell (2023), WRestimates, 500 per group | 0.789 | 0.7893 | 0.00026 | 0.0005 | Pass |
| 39 | ci_one_mean | stats::t.test | 4.6838, 6.4019 | 4.6838, 6.4019 | 8.9e-16 | 1e-08 | Pass |
| 40 | ci_paired_means | stats::t.test, paired | -0.7721, 2.2521 | -0.7721, 2.2521 | 4.4e-16 | 1e-08 | Pass |
| 41 | ci_two_means | stats::t.test, equal and unequal variances | -0.2847, 2.3305, -0.3813, 2.427 | -0.2847, 2.3305, -0.3813, 2.427 | 4.4e-16 | 1e-08 | Pass |
| 42 | ss_ci_one_mean | Moore and McCabe (1999), two sizes; Illowsky and Dean (2023) | 9, 4, 217 | 9, 4, 217 | 0 | 0 | Pass |
| 43 | ci_two_means | Zar (1984), half-width | 0.88 | 0.8824 | 0.0024 | 0.005 | Pass |
| 44 | ss_ci_stratified_mean | Yamane (1967), total | 432 | 433 | 1 | 2 | Pass |
| 45 | ci_one_proportion | stats::binom.test and stats::prop.test | 6 values | 6 values | 0 | 1e-06 | Pass |
| 46 | ss_ci_one_proportion | NIST handbook, 4 of 20; Newcombe (1998); Lachin (2000) | 20, 29, 299 | 20, 29, 299 | 0 | 0 | Pass |
| 47 | ss_ci_stratified_proportion | Yamane (1967), formula of p. 155, total | 1200 | 1200 | 0 | 0 | Pass |
| 48 | ci_two_proportions | Newcombe (1998), 9/10 vs 3/10 | 0.1705, 0.809 | 0.1705, 0.809 | 2.3e-05 | 0.0001 | Pass |
| 49 | ci_two_proportions | Newcombe (1998), with correction | 0.1013, 0.8387 | 0.1013, 0.8387 | 3.1e-05 | 0.0001 | Pass |
| 50 | ci_two_proportions | Newcombe (1998), Miettinen-Nurminen | 0.17, 0.8406 | 0.17, 0.8406 | 5e-05 | 0.0001 | Pass |
| 51 | ci_two_proportions | Gart and Nam (1990), width, 7/25 vs 2/25 | 0.428 | 0.4281 | 7.2e-05 | 0.0005 | Pass |
| 52 | ci_two_proportions | stats::prop.test, Wald, with correction | 0.0214, 0.3786 | 0.0214, 0.3786 | 0 | 1e-08 | Pass |
| 53 | ci_ratio_proportions | Gart and Nam (1988), logarithm + 1/2 | 0.88, 4.32 | 0.8835, 4.3145 | 0.0055 | 0.006 | Pass |
| 54 | ci_ratio_proportions | Gart and Nam (1988), score | 0.84, 4.59 | 0.8435, 4.5941 | 0.0041 | 0.006 | Pass |
| 55 | ci_ratio_proportions | Gart and Nam (1988), score with skewness | 0.82, 4.95 | 0.8219, 4.9544 | 0.0044 | 0.006 | Pass |
| 56 | ci_ratio_proportions | Katz et al. (1978), lower limit | 0.97 | 0.9738 | 0.0038 | 0.005 | Pass |
| 57 | ci_paired_proportions | Newcombe (1998), width | 0.273 | 0.2731 | 5.1e-05 | 0.0005 | Pass |
| 58 | ci_paired_proportions | Agresti and Min (2005), width | 0.22 | 0.2195 | 0.00054 | 0.005 | Pass |
| 59 | ci_paired_proportions | Bonett and Price (2012), width | 0.163 | 0.1625 | 0.0005 | 0.001 | Pass |
| 60 | ss_ci_ve_cohort | O'Neill (1988), n per group | 14224 | 14224 | 0 | 0 | Pass |
| 61 | ss_ci_ve_case_control | O'Neill (1988), cases, 4 controls per case | 280 | 281 | 1 | 1 | Pass |
| 62 | ss_ci_ve_cohort | World Health Organization (2021) formula, 18 designs | 18 values | 18 values | 0 | 0 | Pass |
| 63 | ss_ci_ve_case_control | World Health Organization (2021) formula, 18 designs, 2 controls | 18 values | 18 values | 0 | 0 | Pass |
| 64 | ci_auc | Hanley and McNeil (1982) formula written out | 0.7151, 0.8849 | 0.7151, 0.8849 | 0 | 1e-08 | Pass |
| 65 | ss_ci_hazard | Nelson (1982), events | 10 | 10 | 0 | 0 | Pass |
| 66 | ci_hazard | Chi-square limits written out | 0.3054, 0.7418 | 0.3054, 0.7418 | 5.6e-17 | 1e-08 | Pass |
| 67 | ss_win_ratio | O'Donnell (2023), WRestimates, total | 1376 | 1376 | 0 | 0 | Pass |
| 68 | ci_two_means | Moore and McCabe (1999), unequal variances | 1.2, 18.7 | 1.2375, 18.6825 | 0.037 | 0.05 | Pass |
| 69 | ci_one_proportion | NIST handbook, 4 of 20, exact, 90% | 0.0714, 0.401 | 0.0714, 0.401 | 8.8e-07 | 2e-06 | Pass |
| 70 | ss_logrank | Wu (2018, p. 77), 30% in control, same three formulas | 626, 656, 698 | 625, 656, 698 | 1 | 1 | Pass |
| 71 | ss_logrank | Lachin (2000, p. 413), hazards 0.18 and 0.15 vs 0.3 | 222, 128 | 222, 128 | 0 | 0 | Pass |
| 72 | ss_paired_survival | Jung (2008), Table I, 24 designs | 24 values | 24 values | 1 | 1 | Pass |
| 73 | ss_ci_ve_case_control | O'Neill (1988, p. 1286), 1 control per case | 336 | 336 | 0 | 0 | Pass |
