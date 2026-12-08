# Recorded airway rescue cannot erase the pediatric hypoxemia difference

In [the December 2026 randomized pediatric positioning trial](https://jamanetwork.com/journals/jamapediatrics/article-abstract/2857322), 12 of 634 children in the lateral group had a recorded severe hypoxemia episode, versus 56 of 630 in the supine group. A concern in an open-label airway trial is that rescue could prevent a low reading from being recorded. Even if every lateral-group rescue concealed an additional severe event, and no control rescue concealed one, the observed difference still favors the lateral group by **4.00 percentage points**. This is a robustness result for the published sample, not an instruction for positioning a patient.

## What the public totals do and do not show

| Outcome through pediatric recovery-unit discharge | Lateral, n=634 | Supine, n=630 | Measured risk difference, percentage points |
|---|---:|---:|---:|
| Hypoxemia (SpO₂ ≤90% for at least 5 seconds) | 26 | 83 | −9.07 |
| Severe hypoxemia (reported threshold SpO₂ ≤85%) | 12 | 56 | −7.00 |
| Hypoxemia or oxygen-flow increase (reported composite) | 26 | 84 | −9.23 |
| Any recorded airway rescue | 19 | 75 | −8.91 |

The published composite with oxygen-flow increase adds zero lateral and one supine event; it is not the broader union with **any recorded airway rescue**. Without assuming any overlap between the reported hypoxemia and rescue counts, the broader union has 26–45 lateral versus 83–158 supine events. Its sharp observed risk difference spans **−20.98 to −6.08 points**. In the one-sided masking scenario for severe hypoxemia, the most unfavorable count is (12 + 19)/634 versus 56/630, **−4.00 points**. We do not assume rescue caused or concealed an event when calculating the union; the separate masking scenario deliberately assumes the most unfavorable assignment for the lateral group.

The earlier [randomized trial in sedated adults](https://www.bmj.com/content/390/bmj-2025-084539.full) explicitly reported the broader union: 77/1,073 versus 173/1,070 (−8.99 points), consistent in direction. Its adult severe margin, however, does **not** withstand the same all-rescues one-sided stress test (worst-case +2.32 points). The adult trial evaluated a fixed first 10 minutes; the pediatric trial followed children until recovery-unit discharge and reported a 2.5-minute difference in average stay. These data do not identify what would have happened at one fixed observation time in every child, and the two trials were not pooled.

[The WHO registration record](https://trialsearch.who.int/Trial2.aspx?TrialID=ChiCTR2600119849) marks the March 4, 2026 registration prospective and lists ordinary hypoxemia as the primary endpoint and severe hypoxemia and airway intervention as secondary endpoints. It also lists adverse effects. The public outcome counts used here do not establish comparative rare-event safety, longer-term outcomes, or the sizes of any measurement or ascertainment biases. In particular, the rescue bound covers only events that could be hidden among **recorded** interventions. No unreported follow-up or missing-event rate was assumed.

## Replay

Run `python3 bounds.py`. It computes the ranges in exact rational arithmetic and independently enumerates all possible 2×2 overlap tables to confirm them. These are bounds on observed counts, not confidence intervals or estimates of benefit in other settings. No individual data were used; no external peer review of this note is claimed.
