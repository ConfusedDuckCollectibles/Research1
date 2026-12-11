# In the FOCUS stroke trial, what could count as successful reperfusion without a complication?

**The answer changes depending on which complication is counted.** In the published FOCUS cohort, cooling was associated with fewer bleeds seen on imaging but also with fewer successful reperfusions. The reported totals are enough to put exact limits on how often the same patient could have had both successful reperfusion and no specified complication.

| Exploratory joint outcome | Cooling, out of 130 | Thrombectomy alone, out of 128 | Possible crude difference, percentage points |
| --- | ---: | ---: | ---: |
| Successful reperfusion without any intracranial bleeding on imaging | 85–95 | 68–70 | +10.70 to +19.95 |
| Successful reperfusion without symptomatic intracranial bleeding | 116–120 | 118–120 | −4.52 to +0.12 |
| Successful reperfusion without a reported procedure-related complication | 109–119 | 120–122 | −11.47 to −2.21 |

These are **bounds on the observed study arms**, not population treatment-effect bounds, estimates of the missing overlaps, or confidence intervals. The individual joint outcomes were not prespecified. Imaging-only bleeding is not being called irrelevant: the point is that a positive result using imaging findings does not carry over to either of these other definitions.

## What the published totals allow

[FOCUS, Che et al., JAMA, December 11, 2026](https://doi.org/10.1001/jama.2026.23967) reported 120 vs 126 successful reperfusions (mTICI 2b or 3), 35 vs 58 intracranial hemorrhages of any kind, 4 vs 8 symptomatic intracranial hemorrhages, and 11 vs 6 procedure-related complications, in the cooling and control arms, respectively. The hemorrhage measures concern the paper's early window, while reperfusion is the procedure result. Subtracting symptomatic from all hemorrhage, 19 of the 23 fewer reported events were in the nonsymptomatic category; those are differences in reported counts, not a mediation analysis.

With sample size \(n\), \(r\) successful reperfusions and \(h\) events of a specified harm, the count with success and no harm lies between \(\max(0,r-h)\) and \(\min(r,n-h)\). Both endpoints are attainable because the possible overlap with harm can be assigned to fill a 2-by-2 table with the published margins. The two independently assigned arms can realize their extremes separately. The replay enumerates all feasible tables, then verifies the bounds a second way using those formulas.

Sampling uncertainty is much larger than the ranges in the table. For illustration, simple binomial Clopper–Pearson intervals with a Bonferroni correction across the two arms, then taking the union over the unidentified counts, give envelopes that cross zero for all three rows. These are not center-adjusted confidence intervals or a correction across the exploratory endpoints. The primary test of 90-day disability in FOCUS did not establish a benefit.

## Why CHILL-ART does not settle this comparison

[CHILL-ART, Sun et al., JAMA, December 11, 2026](https://doi.org/10.1001/jama.2026.23982) tested a different cooling protocol and used room-temperature saline as its control, rather than no intra-arterial saline infusion. It found better 90-day functional independence on its primary endpoint. On the **same** functional-independence endpoint, FOCUS reported an adjusted risk ratio of 1.07 (0.84–1.37) and CHILL-ART 1.36 (1.05–1.76). A descriptive contrast of these two estimates is 1.27 (approximate 95% interval 0.89–1.81); on the ordinal disability endpoint it is 1.48 (0.80–2.73). These contrasts use published confidence limits to approximate standard errors and treat study estimates as independent. They neither show that the effects differ nor establish that they are equivalent. They cannot separate the effects of protocol, control, patient mix, or chance.

**Reproduce:** run `python replay.py` with SciPy installed. The code uses public aggregate counts and published effect estimates only. This is an exploratory computational reanalysis, not medical advice or a new experiment. It has not been externally peer reviewed. Analysis and replay were developed with AI assistance.
