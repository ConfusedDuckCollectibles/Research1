# Pregnancy blood-pressure trial: 18% relative, not 18 percentage points

The CHAP trial found fewer composite adverse pregnancy outcomes in the active-treatment group. A U.S. multisociety guideline and a later review describe that reduction as 18% **absolute**. The trial data show a reduction of **6.80 percentage points** among participants with a known outcome, which is about **18% relative** to the comparison group's risk. This check does not change the trial's finding that active treatment lowered the composite outcome.

## Check against the original data

The [CHAP publication, Table 2](https://doi.org/10.1056/NEJMoa2201295) and the [ClinicalTrials.gov results](https://clinicaltrials.gov/study/NCT02299414?tab=results) both give 353/1,170 (30.17%) for active treatment and 427/1,155 (36.97%) for comparison. Subtracting gives 6.80 percentage points. Dividing that difference by 36.97% gives an unadjusted 18.39% relative reduction. The trial's adjusted risk ratio of 0.82 likewise represents an 18% relative reduction. The composite includes severe preeclampsia, medically indicated preterm delivery before 35 weeks, placental abruption, and fetal or neonatal death. The numbers do not describe reductions in any one component.

Of 1,208 and 1,200 randomized participants, respectively, 38 and 45 lack a known primary outcome. Assigning every missing outcome in the most favorable or most unfavorable way produces absolute reductions from 3.22 to 10.11 percentage points. These are exact bounds over assignments of the missing outcomes for the enrolled groups, not confidence limits or proof of statistical significance under all assignments. The publication's Supplementary Tables S9 and S10 use the same extreme assignments. An 18-point reduction cannot be obtained by filling in CHAP's missing outcomes.

Why the wording matters: at the comparison group's observed risk, 18 points would mean about 18.97% in the active arm, not the observed 30.17%. The reciprocal of the actual complete-case difference is about 14.7, consistent with the trial's description of 14 to 15 participants per composite event averted; the reciprocal of 18 points is about 5.6.

## Where the wording appears

- Jones et al., [2025 multisociety high blood pressure guideline, version in *Hypertension*](https://www.ahajournals.org/doi/pdf/10.1161/HYP.0000000000000249?download=true#page=60), p. e271, section 5.5, recommendation-specific supportive text, item 4.
- Harrington et al., [2026 review in *JACC: Advances*](https://www.jacc.org/doi/full/10.1016/j.jacadv.2026.102804), “Chronic hypertension.” Its interval of 0.73–0.92 is CHAP's complete-case risk-ratio interval, not an interval for an absolute difference.

A replacement sentence would be: “The primary outcome occurred in 30.2% versus 37.0%, a 6.8-percentage-point absolute reduction among participants with a known outcome; the adjusted risk ratio was 0.82 (95% CI 0.74–0.92 in the primary imputed analysis).”

## Replay

Run `python3 verify.py` to read the public registry result and recompute the comparisons with exact fractions. Alternatively download the [registry JSON](https://clinicaltrials.gov/api/v2/studies/NCT02299414) and run `python3 verify.py registry.json`. No dependency other than Python 3 is required.

This AI-assisted publication audit uses aggregate counts only and has not been externally peer reviewed. It does not estimate an individualized benefit, revise clinical recommendations, or assert that the studies' wording changed care.
