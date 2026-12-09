# What drove the narrower-range signal in a gestational diabetes monitoring trial?

**About four-fifths of the exploratory adjusted gain came from changing the lower boundary from 63 to 70 mg/dL, not from less time above 140.** The same trial did not show a difference for its prespecified 63–140 mg/dL outcome. The broader and narrower ranges should not be treated as two independent results or read as evidence of fewer severe lows.

This aggregate-only check uses Figure 1 and Tables 2–3 of [Moon et al., JAMA Network Open, Dec. 8, 2026](https://doi.org/10.1001/jamanetworkopen.2026.48022), [NCT06031987](https://clinicaltrials.gov/study/NCT06031987). It neither replaces the trial's modeling nor gives clinical guidance.

## What the cutoff changed

For each person, the difference between the percentage of time in 63–140 and in 70–140 is precisely the percentage in **63 to below 70**. It is also the difference between time below 70 and below 63. Published time-below means imply that this band occupied **2.80%** of assessment time with the scan-based monitor and **4.97%** with fingerstick monitoring in the final assessment. In both arms a CGM sensor provided the outcome; it was blinded in the fingerstick arm.

The two adjusted time-in-range contrasts were +0.70 and +3.87 percentage points. With common analysis rows and a common linear model, subtracting gives an implied adjusted band contrast of **−3.17 points** (monitor minus fingerstick). The independent subtraction of the two reported time-below contrasts agrees at the printed precision. In other words, 3.17 of the 3.87-point narrower-range result reflects the difference in that intermediate low band. Time above 140 contributed only 0.11 points to the positive time-in-range contrast, and its own reported interval crossed zero. The published contrast for time below 54 likewise crossed zero. The subtraction is an accounting identity, not a mediation analysis or proof of a biological effect in the band.

### Why the band’s own significance cannot be recovered

Under one shared linear analysis and a common confidence-interval multiplier, the printed intervals supply five squared half-widths: the variance scale for U = time below 63, M = time below 70, V = time above 140, and for their sums U+V and M+V. These identify the covariance of each below-range measure with V, but not the remaining covariance of U and M.

Project U and M onto V. Their components along V are fixed by those shared covariances; in the orthogonal complement the two vector lengths are fixed but their angle is unknown. Parallel versus antiparallel residuals gives the extremes of the uncertainty in M−U. Treating the printed half-widths as exact gives a compatible half-width of **2.20 to 4.79 points** at the positive-semidefinite covariance level. Applied to the implied −3.17 contrast, the narrow and wide intervals are approximately **[−5.37, −0.98]** and **[−7.96, +1.62]**. The script also constructs nonsingular covariance examples on both sides of zero exclusion. These are demonstrations of summary-level nonidentification, **not** an estimated confidence interval for the band, nor a claim that either covariance example is the true fitted covariance. Raw paired measurements or a direct contrast from the study model are needed.

## What the missing observations can change

The trial randomized 52 to scan-based monitoring and 48 to fingerstick, but the primary modified intention-to-treat analysis included 50 and 43, respectively. Hypothetically completing the unadjusted primary endpoint for all seven omitted participants anywhere on the 0–100% scale gives a trial-sample mean difference from **−3.92 to +10.53 percentage points**, allowing for the rounding of the published arm means. These are extreme assignments, not a sampling confidence interval. They also do not define a 36-week glucose value after a preterm delivery.

For a more interpretable tipping point, if the two omitted scan-arm participants hypothetically averaged the observed scan-arm mean, a full-cohort difference as large as the **4.2-point gap used in power planning** would require the five omitted controls to average about **57.92% or less** in range, compared with 94.4% among observed controls. The 4.2 figure is a design parameter, not a clinical importance cutoff. This is a raw-mean calculation, not a rerun of the adjusted primary analysis.

For small-for-gestational-age births, if each omitted trial participant had a binary outcome, the direction of the full-cohort risk difference would remain lower with the monitor even under the least favorable completion (−2.56 percentage points). But the ordinary two-sided Fisher exact test across completions ranges from **0.0063 to 0.7075**; the direction is not proof of a treatment benefit. The authors also report that their own sensitivity analysis did not establish that benefit.

**Replay:** run `python3 audit.py` from this directory, using only the Python standard library. The input file contains the minimal published aggregates required for the calculation, not participant-level data.
