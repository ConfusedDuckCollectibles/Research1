# Better MRI measures did not mean better clinical scores in PROSPECT-ALZ

**Result.** At the same reported 76-week landmark in this randomized Alzheimer trial, the higher dose of ceperognastat produced **less whole-brain and hippocampal volume loss but worse dementia and daily-function scores** than placebo. Four such endpoint pairs pass a conservative multiplicity check over 48 combinations. This is an aggregate, post hoc check of the trial's published models, not a patient-level relationship, a treatment recommendation, or a validation study for MRI in other trials.

## What the trial reported at 76 weeks

The [PROSPECT-ALZ report](https://doi.org/10.1001/jama.2026.12768) describes a 327-participant randomized trial. Its clinical primary endpoint was at 100 weeks, making a comparison with the 76-week MRI findings potentially hard to interpret. The [registered results](https://clinicaltrials.gov/study/NCT05063539?tab=results) also report modeled clinical and MRI contrasts at week 76. In the overall-population analyses, the 3 mg minus placebo contrasts were:

| Endpoint | Difference | Marginal 95% confidence interval | Direction |
|---|---:|---:|---|
| Whole-brain volume (cm³) | +8.16 | +4.85 to +11.47 | Less volume loss |
| Hippocampal volume (cm³) | +0.12 | +0.08 to +0.17 | Less volume loss |
| Clinical Dementia Rating, sum of boxes | +1.33 | +0.615 to +2.050 | Greater impairment |
| Instrumental activities of daily living | −4.01 | −6.239 to −1.788 | Worse daily function |

Each component has a nominal reported p-value below 0.001. The intervals above are for separate modeled contrasts, not simultaneous intervals. At 100 weeks, the primary low-to-medium tau cohort's integrated cognitive/functional contrast for 3 mg was −3.20 points (95% credible interval −5.354 to −1.042), with a negative difference being unfavorable. That later comparison is not used in the same-window test.

## A joint check without knowing correlations

We used the published directions and p-values for 3 MRI measures, 4 clinical measures, 2 doses and 2 reported populations (48 pairs). Each pair asks whether the MRI measurement favored treatment **and** the clinical measurement worsened. If either directional component contradicts the estimated direction, its test p-value is set to 1. Otherwise, the published two-sided p-value is used conservatively for that component. We use the larger of the two component p-values: if the proposed opposition is false, at least one component null is true. Consequently the pair test does not need the correlation of MRI and clinical estimates. Applying Bonferroni across all 48 pairs controls this exploratory family if the component tests are calibrated; even rounded p-values are checked at the unfavorable edge. Both brain-volume measures paired with both clinical outcomes above are below **0.048** after adjustment. This is not the protocol's confirmatory gated procedure, which tests clinical benefit and uses a different contrast window for those gated tests.

The low-to-medium tau cohort's nominal lateral-temporal tau PET p-value of 0.040 does not survive Holm correction across five regions and two doses in that cohort (adjusted p about 0.40; about 0.80 when both populations are included). That is a different measurement from MRI volume and does not prove there was no target effect.

As a separate dose check, the registry's 3 mg minus 0.75 mg point estimates on the dementia-rating score were +1.23 in the low-to-medium tau cohort and +1.27 overall. A conservative normal-approximation lower bound remains positive (+0.279 and +0.221) even allowing for the full rounding cells and every correlation between the two published arm estimates: the contrast standard error is at most the sum of the two arm standard errors. This does not establish equivalent MRI effects at the two doses.

## Limits and reproduction

Available data and model assumptions still matter. The higher-dose overall MRI analysis included 78 participants and the CDR-SB analysis included 101 of 109 randomized to that arm. Those counts concern contributing analysis sets, not observed paired outcomes at week 76. They imply at least 70 people contributed to both analysis sets, but cannot reveal whether any individual's scan improved while their clinical status worsened, whether differential missingness shifted the estimates, or what tissue change produced the MRI result.

- [ClinicalTrials.gov registry JSON](https://clinicaltrials.gov/api/v2/studies/NCT05063539), study update June 12, 2026, SHA-256 `3407daed8a8ab99f44d62e6aad4d71ff4f0616dc15618b2e872d86f9cc71fa4d`.
- [Posted statistical analysis plan](https://cdn.clinicaltrials.gov/large-docs/39/NCT05063539/SAP_003.pdf), sections 4.9.2–4.9.3, SHA-256 `58112f403e8d99c25d82f86508fe3ae2efff751ab7ad54130f7982c3552777c2`.
- Download the registry JSON as `ct.json`; run `python3 audit.py ct.json` and `python3 check.py ct.json`. The checks use only aggregate records, and the second script independently locates the key records by descriptive names. See [the replay](replay.txt).

This AI-assisted secondary audit has not been externally peer reviewed.
