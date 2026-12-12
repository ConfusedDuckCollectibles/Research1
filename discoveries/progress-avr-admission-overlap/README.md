# How much of PROGRESS’s hospitalization gap coincided with delayed valve replacement?

**Result.** PROGRESS reported heart-failure hospitalization in 26 of 373 patients assigned to early transcatheter aortic-valve replacement (TAVR) and 52 of 371 assigned to clinical surveillance. Its clinical-surveillance section identifies 28 patients whose later replacement was associated with a hospitalization for new or worsening heart failure. That overlap is large enough to account numerically for the entire crude hospitalization gap, but the report does not say how many of these patients also had a separate heart-failure admission. The direction of the contrast for hospitalization *apart from those linked admissions* is therefore not identified by the published counts. In contrast, the raw directions of the original primary composite and sustained health-status response survive worst-case assignment of their separately reported unavailable outcomes.

This is a post-publication aggregate-data sensitivity analysis. It is not independently peer reviewed, a reanalysis of patient-level time-to-event data, a claim that any admission was unnecessary, or a recommendation about when to replace a valve.

## Sources and exact contrast

[Généreux et al., *NEJM*, 2026](https://doi.org/10.1056/NEJMoa2607326), Results and Table 2, report the following counts (early TAVR / surveillance):

| Quantity | Early TAVR | Clinical surveillance |
|---|---:|---:|
| Randomized | 373 | 371 |
| Primary effectiveness event: death or heart-failure event | 60 | 85 |
| Primary effectiveness status available at two years | 356 | 341 |
| At least one heart-failure hospitalization | 26 | 52 |
| Alive with sustained ≥10-point improvement in KCCQ-OS | 134 of 344 | 76 of 327 |

The report’s clinical-surveillance subsection identifies 28 of the 66 patients with a heart-failure event contributing to the primary endpoint who underwent delayed valve replacement associated with a heart-failure hospitalization. A Class 1 indication for replacement was reported in 21 of those 28. In the [investigators’ presentation](https://assets-us-01.kc-usercontent.com/6239a81e-8f0f-0040-a1df-b4932a10f6ae/fa02c2ef-9d31-4d52-a690-a785f7a5a7c5/2026_PROGRESS%20Trial%20Results_Genereux%20-%20TCT%20presentation%202026_VF.pdf), “Rigorous Definition of HF Event and HF Hospitalization” shows that replacement alone did not count: new or worsening symptoms, objective evidence, and treatment escalation were required. The same presentation independently confirms follow-up availability, hospitalization Kaplan–Meier estimates, and the prespecified hierarchy.

## A count sensitivity, not a replacement endpoint analysis

Let `r` be the number of the 28 linked patients who would no longer be counted in the surveillance hospitalization endpoint if only their linked admission were omitted. A patient who also had any retained qualifying hospitalization is still counted. The report does not identify (r), so `0 ≤ r ≤ 28`. Keep the original randomized denominators and the 26 known early-TAVR hospitalizations fixed. These are crude recorded proportions, not Kaplan–Meier estimates.

| Sensitivity scenario | Surveillance patients counted | Surveillance minus early TAVR |
|---|---:|---:|
| Published count (no linked admissions omitted) | 52 | +7.05 percentage points |
| Omit up to the 7 linked admissions in people without a documented Class 1 indication, all 7 having no separate qualifying admission | 45 | +5.16 points |
| Omit all 28 linked admissions, none of the 28 having a separate qualifying admission | 24 | −0.50 points |

The crude direction flips only if at least **27 of the 28** fall out of the endpoint. Restricting the exercise to the seven without a documented Class 1 indication cannot flip it. These endpoint counts do not tell us whether the plausible value of (r) is close to either extreme. The Class 1 indication is for valve replacement, not a determination of whether hospitalization was avoidable. No counterpart exclusion from the early arm is attempted, so these scenarios do not estimate a symmetric alternative treatment effect.

For context, the published Kaplan–Meier hospitalization estimates were **7.4% versus 14.9%**, and the prespecified first secondary endpoint (death, stroke, or heart-failure hospitalization) did not meet the superiority threshold (P=.07). Hence the hospitalization and health-status secondary comparisons should not be recast as confirmatory tests.

## Two directions that are not lost to worst-case missing outcomes

These checks use separate outcome-specific denominators and make no deletion of recorded events. In the primary composite, the 17 and 30 people without two-year status, respectively, could all be assigned either outcome. The least favorable assignment for early TAVR is 77/373 versus 85/371, still **2.27 percentage points** fewer recorded-or-imputed composite events with early TAVR. This is a bound on the direction of the risk difference, not a p-value under worst-case assumptions.

For the sustained symptom/function measure (Kansas City Cardiomyopathy Questionnaire, overall summary score), there are at most 29 and 44 unevaluable people. Assigning all 44 in surveillance a favorable outcome and none of the 29 in early TAVR yields 134/373 versus 120/371, still **3.58 points** more favorable responses with early TAVR. This addresses missing outcome status only, not expectancy in an open-label trial, selection into follow-up visits, unmeasured harms, or multiplicity.

## What this leaves open

The published randomized comparison measures the care strategies as delivered, including genuine heart-failure deterioration treated during an admission with delayed replacement. The count exercise does not show that the observed admissions were artifacts, or whether valve treatment lowers admissions separately from that pathway. Patient-level dates, recurrent admission indicators, and a common rule for marking procedure-linked admissions in both groups would be needed for that analysis. The headline composite finding (16.7% versus 23.9% by Kaplan–Meier) is unchanged.

Run `python3 check.py` from this directory. The checker tests the margin bounds two ways (direct endpoints and enumeration) using only published aggregates. No participant data or figures are redistributed. Drafted and checked with AI assistance.
