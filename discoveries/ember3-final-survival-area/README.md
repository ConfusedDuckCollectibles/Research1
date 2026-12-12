# EMBER-3: average survival over the first three years

**Result:** In the final EMBER-3 monotherapy comparison for ESR1-mutated advanced breast cancer, the published curves give about **3.25 additional months alive, on average, during the first 36 months** (26.51 vs 23.26 months). The same curves show about **1.45 additional months within 24 months**, and essentially no difference within 12 months. This is a different measurement from the reported 11.2-month difference in median survival. Neither measurement estimates the mean difference over a patient's lifetime.

This is an exploratory, aggregate-only reanalysis for research. It is not an independent trial, a treatment recommendation, evidence that every participant lived longer, or a claim that the trial met its survival endpoint.

## What the best available aggregate data show

The [investigators' final report, SABCS GS3-1](https://sabcs.org/events/2026/general-session-3-2/) uses the June 26, 2026 cutoff and reports medians of 34.4 and 23.2 months and 36-month survival of 47.8% and 30.6%. Overall survival was a secondary endpoint. Only two of the three primary progression-free survival comparisons passed; the final overall-survival comparison did not reach its prespecified significance boundary. See also the [investigators' prior follow-up](https://pubmed.ncbi.nlm.nih.gov/41391667/) for the multiple-testing setup and the earlier cutoff. Do not substitute the [original FDA review](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2025/218881Orig1s000MultidisciplineR.pdf)'s restricted-mean progression-free endpoint for final overall survival.

The [sponsor's published final survival figure](https://inluriyo.lilly.com/hcp/efficacy), titled “Overall Survival for Inluriyo vs fulvestrant or exemestane,” displays randomized groups of 138 and 118. Its two vector layouts yield the same areas to within 0.001 months after independent calibration. At 36 months 42 and 20 participants were still at risk. Our calibrated survival at Month 36 is 47.87% and 30.68%, within a tenth of a percentage point of the investigators' figures. The plotted 50% threshold is within the stated vertical calibration tolerance at the sponsor's reported treatment median; read the official medians from the investigators rather than treating the chart as the exact event data.

| Horizon | Imlunestrant: mean months alive within horizon | Control: mean months alive within horizon | Difference |
| --- | ---: | ---: | ---: |
| 12 months | 11.11 | 11.10 | +0.01 |
| 24 months | 20.03 | 18.59 | +1.45 |
| 30 months | 23.45 | 21.24 | +2.21 |
| 36 months | 26.51 | 23.26 | +3.25 |

The average advantage accumulated mostly after year one. Roughly 1.44 of the 3.25 months accumulated during the second year and 1.80 during the third year. This does not show that a treatment effect starts at any particular time, nor that the people alive late are comparable if analyzed as selected survivor groups.

## Why the positive estimate is not a new confirmatory result

The published risk table is not an event-by-event risk table. Using it to bracket the Greenwood variance of the area ([formula and derivation context](https://pmc.ncbi.nlm.nih.gov/articles/PMC11638402/)), the widest approximate nominal 95% interval at 36 months is about **−0.19 to +6.68 months**. This is an illustrative uncertainty envelope, not the trial's confidence interval, and it is not adjusted for choosing horizons or for the trial's multiple-testing plan. Risk-table uncertainty alone makes it inappropriate to say whether the nominal interval from exact data would exclude zero. Relaxing the usual assumptions about independent censoring more drastically, conservative outer bounds from the known follow-up and displayed deaths alone are **−2.02 to +7.48 months** for the same contrast. These are not confidence intervals or sharp bounds; their inclusion of zero means these deliberately coarse calculations do not certify the sign under arbitrary missing outcomes, not that every value is attainable.

## Replay

Python 3, standard library only. Download the two source figures directly from their publisher and do not commit them:

```sh
base=https://inluriyo.lilly.com/assets/images/hcp/efficacy/us_ember_3_eff_os_esr1_dual_km
curl -fLsS "${base}_desktop.svg" -o desktop.svg
curl -fLsS "${base}_mobile.svg" -o mobile.svg
python audit.py desktop.svg mobile.svg
python sensitivity.py desktop.svg mobile.svg
```

Original figure SHA-256, desktop `89b08211ed5c6d2c939a14fc3a10167fe2bd0592012439b17980664179ed0b10`; mobile `bda8e0b80304c23d48ab853014b4a17eec0b312ae231b2e698f68c2e4f758b19`. The solid curve is imlunestrant and the dashed curve is control. Parse polylines, calibrate separately to the published axes, and integrate the horizontal steps exactly in chart coordinates; midpoint quadrature independently checks the numerical integration. Artwork can change; do not assume a different hash is the same analysis.

If a step changes survival from p to q, its Greenwood multiplier is (p/q−1)/Y, where Y is the number at risk immediately before that step. Bound Y by the adjacent reported counts, allowing ±0.15 months of chart-timing uncertainty and ±0.001 in survival for chart calibration. Weight each term by the squared area of the tail through the chosen horizon and add variances across arms. For the more pessimistic missing-outcome calculation, everyone in the risk table at the horizon contributes the full horizon to the observed-alive lower bound; earlier removals contribute at least to their interval's start, with one definite observed death credited to its earliest plausible event time at each fully interior drop. For the upper bound, assume all participants reach the horizon except for at least one observed death per displayed step. Neither procedure estimates missing individual observations or uses any private records.

Independent AI-assisted analysis, not externally peer reviewed. No sponsor artwork or participant-level records redistributed.
