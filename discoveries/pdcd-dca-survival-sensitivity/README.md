# How stable was the earlier dichloroacetate survival comparison?

**Every published analysis had a lower observed death rate with dichloroacetate. The size and statistical precision of that difference were less stable.** In all three sensitivity analyses that both counted follow-up after stopping and did not match with replacement, the upper end of a simple exact 95% incidence-rate ratio interval included equal rates. One of those three also had a published log-rank P value of 0.0899, versus 0.027 in the main analysis. These comparisons use overlapping groups, not independent replications.

This is an independent, non-peer-reviewed check of the historical comparison in [Stacpoole et al., JCI Insight, 2026](https://doi.org/10.1172/jci.insight.200149) and its [Figures S1–S10](https://df6sxcketz7bb.cloudfront.net/manuscripts/200000/200149/jci.insight.200149.sd.pdf). It is **not** a reanalysis of the FDA's December 11 approval estimate. The [approval announcement](https://www.fda.gov/news-events/press-announcements/fda-approves-first-treatment-primary-pyruvate-dehydrogenase-complex-deficiency) cites about an 83% lower estimated risk at 3.5 years, using a broader evidence package that included expanded access. The announcement does not provide the corresponding arm-level death counts, person-time, or full matching specification. None of our calculations estimate, confirm, or refute that 83% figure.

## What changes when follow-up changes?

The publication's main historical comparison matched 28 trial participants to 28 people in a natural-history cohort and recorded no deaths over 59.3 person-years in the treated group versus four over 39.9 in the historical group. The phase III randomized crossover comparison was separate. Its main motor-function outcome did not show a statistically significant difference (P = 0.512), and it did not randomize participants to the two long-term cohorts used in this survival comparison.

| Published comparison | Published log-rank P | Observed death-rate ratio | Upper end of the central exact 95% rate-ratio interval |
|:--|--:|--:|--:|
| Main sex- and age-matched analysis | 0.0270 | 0.000 | 1.019 |
| S1: Keep follow-up after stopping | 0.0357 | 0.132 | 1.178 |
| S2: Exclude 1980s births | 0.0255 | 0.000 | 1.023 |
| S3: Keep follow-up after stopping and exclude 1980s births | 0.0899 | 0.167 | 1.690 |
| S8: Keep follow-up after stopping and change age imputation | 0.0357 | 0.129 | 1.154 |

The other rows are in [the input table](aggregate.csv) and checker. Six of the nine rows not labeled as matching with replacement have an upper limit of at least 1 under this benchmark. We report descriptive rates only for S9–S10 because reusing controls can violate the independence assumption. We do not combine the rows or treat the number above and below a threshold as a formal test.

The main data give an exact one-sided probability of 0.0262 under equal constant rates. A historical background rate 1.33 times that in the treated cohort would put the one-sided probability at 0.05 in this model even with no treatment effect. This is a **sensitivity threshold**, not an estimate that historical mortality was in fact inflated by 33%. The [FDA's 2025 complete-response letter](https://download.open.fda.gov/crl/CRL_NDA218679_20250827.pdf#page=2) highlighted differences in era, diagnosis and ascertainment in the earlier external control. The approval later cited expanded evidence, so the old letter should not be read as the FDA's assessment of the final package.

## Reproduce the calculation

Run `python3 check.py`. The inputs are aggregate counts, person-time and published P values transcribed from the main text and appendix, checked visually against the printed tables. No individual follow-up times or records were reconstructed. We also checked the calculations against SciPy's binomial CDF and beta quantile.

The calculation conditions on the combined death count under two independent constant-rate Poisson processes. If the ratio of treated to historical death rates is r, the probability an observed death comes from the treated cohort is r × treated time / (r × treated time + historical time). The upper limit inverts the 2.5% lower binomial tail. This exact calculation is exact **for that model**, not an exact matched-pair or time-to-event analysis. It does not model changing hazards, differences between matched pairs, selection, informative censoring, or differences in how deaths were ascertained. Fig. S3 is an observed published sensitivity, not evidence that a treatment has no benefit; the results show why the earlier comparison alone cannot pin down the size of the survival effect.

AI-assisted analysis, checked with two numerical implementations; not independently peer reviewed. Research commentary, not clinical guidance.
