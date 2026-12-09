# How much does follow-up matter for the vitamin D trial's school-age height result?

**A small difference among children whose heights went unmeasured would erase the observed school-age height gap.** Across all randomized children, opposite shifts of about **0.060 standardized height units** in the two missing groups are enough. The published visit-specific estimates also do not establish a lasting height difference. This check does not re-fit the longitudinal model or give advice about supplements.

## What was measured

The [VIDI2 follow-up](https://doi.org/10.1001/jamanetworkopen.2026.47723) of a two-arm Finnish infant trial reported follow-up height or growth values for **187 of 495** children randomized to the standard arm and **202 of 492** randomized to the higher arm. Both arms received vitamin D. The paper's longitudinal analysis cohort uses slightly different denominators, 489 and 486; only 406 and 418, respectively, were invited to the 6-to-8-year follow-up. We keep those three populations distinct.

Among children with late measurements, Table 2's displayed mean heights after age and sex standardization were +0.070 and −0.003 SDS, respectively. SDS is measured relative to Finnish age- and sex-specific reference distributions. The published unadjusted contrast was +0.07 SDS (95% CI −0.13 to +0.28). In raw centimeters the point estimate went the other way (−0.27 cm; −1.58 to +1.04); these are different estimands and neither interval excludes zero.

The trial's group-by-time test is a different question from a lasting size difference. The unadjusted longitudinal visit-specific contrasts at 6 months, 1 year, 2 years and 6–8 years were +0.04, +0.12, +0.04, and +0.07 SDS, and all four 95% intervals include zero. The adjusted interaction (reported P=.04) can coexist with this: it tests the pattern across visits, not whether the higher arm is definitively shorter at the last visit. The [earlier infant-growth publication from the same trial](https://pubmed.ncbi.nlm.nih.gov/33347567/) also distinguished changes over part of infancy from differences in body size. This audit neither dismisses a possible transient effect nor interprets the absence of a clear late difference as equivalence.

## Tipping point for the unmeasured heights

Let δ be the missing children's average SDS minus the measured children's average in their own arm. If q is the missing fraction, the completed arm mean shifts by qδ. Subtracting the two completed arm means therefore gives the observed difference plus \(q_{\rm standard}\delta_{\rm standard}-q_{\rm higher}\delta_{\rm higher}\). Solving for zero is exact with the displayed rounded arm averages.

| Population used for the denominator | Higher-arm missing mean increase needed if only that arm changes | Equal and opposite shifts needed |
|---|---:|---:|
| All randomized children | +0.124 SDS | 0.060 SDS each |
| Longitudinal analysis cohort | +0.125 SDS | 0.061 SDS each |
| Invited to late follow-up only | +0.141 SDS | 0.069 SDS each |

For example, in the all-randomized population, hypothetically allowing the unmeasured children in each arm to average within ±0.10 SDS of children measured in that arm gives a completed difference from **−0.048 to +0.194 SDS**. This is a sensitivity range across assumptions, not a sampling confidence interval, and it does not tell us how the missing children actually grew or what a different longitudinal model would estimate. The invited-only calculation conditions on the follow-up selection and is not a randomized-cohort analysis.

## One reporting mismatch

The Results paragraph gives an age-6-to-8 vitamin D threshold count as **93 of 275** and labels it **38.8%**. Those counts divide to **33.82%**. If 93 and 38.8% are correct, rounding to one decimal instead implies a denominator of 240. The printed line alone does not establish which number should be corrected. This descriptive mismatch is separate from the randomized height comparison and does not enter the sensitivity analysis.

Run the Python script from this directory to reproduce the aggregate arithmetic with the standard library. No participant-level records were used.
