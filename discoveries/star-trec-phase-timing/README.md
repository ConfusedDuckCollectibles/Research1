# STAR-TREC: where the 12-month surgery difference came from

In the [STAR-TREC rectal cancer trial](https://doi.org/10.1016/S1470-2045(26)00228-7), the pooled 12-month estimate of being alive without total mesorectal excision (TME, major rectal surgery) was **78.5% after long-course chemoradiotherapy vs 60.6% after short-course radiotherapy**. A replay of the published counts puts **91% of the observed difference in major surgery before surveillance**, during the initial response-assessment and conversion period. The larger phase III cohort shows a smaller difference than the pooled estimate. Neither result establishes better long-term cancer control.

## Timing, rather than just the pooled percentage

These are observed counts among participants retained in the modified intention-to-treat analysis, not Kaplan–Meier estimates. Initial conversion and later salvage after surveillance are separate categories ([paper](https://eprints.whiterose.ac.uk/id/eprint/245182/7/PIIS1470204526002287.pdf), Figure 2; [appendix](https://ars.els-cdn.com/content/image/1-s2.0-S1470204526002287-mmc1.pdf), pp. 206–207, 209, 220).

| Cohort | Long / short denominator | Converted to TME before surveillance | Later salvage TME by 12 months | Excess initial conversion with short course | Excess late salvage with short course |
|---|---:|---:|---:|---:|---:|
| Pooled | 163 / 168 | 27 / 55 | 8 / 11 | +16.17 pp | +1.64 pp |
| Phase II | 38 / 40 | 6 / 21 | 1 / 3 | +36.71 pp | +4.87 pp |
| Phase III | 125 / 128 | 21 / 34 | 7 / 8 | +9.76 pp | +0.65 pp |

The denominator in each column is the full retained arm, **not just people entering surveillance**. The share arises from additively decomposing the excess observed TME rate, 16.17 / (16.17 + 1.64), not a mediation estimate or a comparison among people who responded. There were no reported deaths in these two organ-preservation arms within 12 months. Phase-specific salvage counts follow from the reconciled risk sets at 12 months and Appendix 21’s initial conversion counts.

## How much can missing 12-month outcomes explain?

Assign *every* pre-treatment withdrawal and early censor a success or failure, and divide by all originally randomized participants in the report's recruitment window. Using the pooled and phase III risk tables and the reconciled phase II caption gives:

| Cohort | Randomized per arm | Known alive and TME-free, long / short | Unknown status, long / short | Long minus short: range over all assignments |
|---|---:|---:|---:|---:|
| Pooled | 172 | 127 / 101 | 10 / 5 | +12.21 to +20.93 pp |
| Phase II | 40 | 31 / 16 | 2 / 0 | +37.50 to +42.50 pp |
| Phase III | 132 | 96 / 85 | 8 / 5 | +4.55 to +14.39 pp |

These are finite-sample missing-outcome bounds, **not confidence intervals**. They do not include the later-enrolled cohort outside this 12-month report. The difference between the two phases is at least 23.11 pp in these completions, but the exact conditional test of a common odds ratio gives p from 0.0035 to 0.169 across completions. That sensitivity, the changed enrollment design, and outcome-informed timing of the pooled report all argue against treating the interaction as confirmed. The phase III point estimates themselves were 77.5% and 67.0%, with a reported hazard-ratio interval crossing 1.

**Source inconsistency check.** The printed 12-month short-course risk-table cell in the Appendix 8 phase II graph is 13, but that appendix's text says 16. Sixteen matches the 40.0% curve with zero censored and reconciles the phase III count of 85 with the pooled count of 101. Marking the three discrepant statuses unknown instead does not change the pooled or phase II lower bound, or the main interpretation. The script reports that stress check separately.

## What it does not show

Avoiding early major surgery is a meaningful finding under the trial's response-adapted strategy. It does not establish the planned **30-month** endpoint of avoiding TME, stoma and local recurrence, and fewer early conversions do not show better distant disease control or survival. The comparison is between randomized organ-preservation strategies, not a randomized comparison against immediate surgery for all of phase III. Later follow-up, especially differences in recurrence and function, matters.

Run `python replay.py` using the Python standard library. The script uses public aggregate counts only, represents percentages as exact fractions, and independently checks the conditional probability weights by a ratio recurrence. It does not infer patient-level time-to-event data or recommend treatment.
