# What missing day-29 measurements can change in the mebufotenin trial

The phase 2b depression trial reported an adjusted 5.3-point improvement advantage at day 29 for its primary comparison, 12 mg versus the very-low-dose comparator. We checked a different question: **could the small number of unmeasured participants alone reverse the observed comparisons?** The mean-score advantage can be reversed by extreme missing outcomes in both groups, but the fraction whose score improved by at least half retains an advantage in every tested assignment of missing binary outcomes.

## Two questions, two answers

The [published trial](https://doi.org/10.1001/jama.2026.18380) and [posted registry results](https://clinicaltrials.gov/study/NCT05870540?tab=results) give the following counts. The registry says these are the numbers with available day-29 MADRS scores; its modeled comparison reproduces the primary 5.3-point difference. We use the article’s descriptive observed means, not its covariate-adjusted estimate, for the next calculation.

| Group | Assigned | Day-29 score available | Mean observed improvement |
| --- | ---: | ---: | ---: |
| Comparator | 74 | 68 | 5.5 |
| 8 mg | 46 | 43 | 12.5 |
| 12 mg | 73 | 68 | 11.1 |

**Mean improvement.** A score change lies between −60 and +60 using only the scale’s limits. Filling every unmeasured change with those extremes in the two directions leaves the 12-mg full-group mean difference between about **−3.69 and +14.26 points**. If the missing people in just one arm stayed at their observed arm’s mean, no physically allowed value in the other arm could reverse the difference. In a symmetric stress test, the missing members of the two arms would need to depart from their observed arm means by about **37.4 points in opposite directions** to erase the crude difference. These are scale-only calculations using rounded observed means, not a reanalysis of the primary mixed model and not a claim that such polar outcomes occurred.

**At least 50% improvement.** The article reports 35%, 34%, and 12% response for the 8-mg, 12-mg and comparator groups. We enumerate every whole-percent-compatible crude count, allowing each denominator to range from the registry’s assessed count to the full assigned count, then allow every missing score to be a response or nonresponse. We assume reported responses are observed, not imputed positive responses. Even after this rounding allowance, the smallest difference is **+12.34 percentage points** for the 8-mg group and **+11.24 points** for the 12-mg group. For remission, the corresponding worst cases are +7.70 and +0.22 points. These are descriptive sample bounds, not confidence intervals or confirmatory tests.

## What this does not remove

The [posted protocol](https://cdn.clinicaltrials.gov/large-docs/40/NCT05870540/Prot_SAP_000.pdf) separates expectations measured before treatment from guesses about assignment measured on day 2. The publication found functional unmasking among participants and clinicians, with stronger masking of the independent raters. A null correlation with **predose** expectations does not estimate the effects of knowing or guessing one’s group **after** treatment. Missingness and unmasking are different issues. The positive binary bound addresses the former, not the latter, and cannot partition pharmacologic and expectancy effects. The trial did not establish superiority of one active arm over the other.

Run `python3 audit.py` for an exact rational replay. It uses only the published aggregate counts and scale limits. It does not provide clinical recommendations. AI-assisted, December 9, 2026, not externally peer reviewed.
