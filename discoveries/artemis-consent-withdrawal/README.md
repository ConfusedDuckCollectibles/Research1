# ARTEMIS-008: the 15 early withdrawals cannot erase the one-year survival gap by themselves

In the [ARTEMIS-008 randomized trial](https://doi.org/10.1016/S0140-6736(26)02194-X), interim one-year survival was 64.5% with risvutatug rezetecan versus 43.3% with topotecan. On the [investigators' conference slide](https://kolpulse.com/hubfs/conference-slides/wclc26/HSDmorTbkAAkxpg.jpg), 15 people assigned to topotecan withdrew consent without receiving it and were censored at withdrawal. What if all 15 had actually survived at least a year?

**Changing only those 15 observations cannot erase the reported gap.** Even keeping every one of them alive and under observation through one year raises the control-arm Kaplan–Meier estimate to at most **58.43%** under a conservative bound. That is still at least **6.02 percentage points** below the treatment estimate, allowing for rounding. This is a sensitivity check on the published survival curves, not a confidence interval. It does not assume that the originally unobserved participants died. It holds the treatment curve and all other observation times and outcomes fixed; it does not address all other possible informative censoring or post-treatment differences.

## Bound from the public numbers

Consider a control-arm survival step with `d` deaths among `r` at risk. Its contribution to minus log survival is the integral of `1/x` from `r−d` to `r`. Retaining `k` additional people alive shifts the integrand to `1/(x+k)` with the same limits. For every step through 12 months, the original risk set after deaths was at least **27**, because 27 participants were still at risk at the later 15-month landmark. This avoids needing to know how the table handles events exactly at 12 months. Thus the ratio of new to old minus log survival for each step is at least `27/(27+15)`. Summing gives an upper bound of `0.4335 ** (27/42)`. Allowing a reinstated patient to die by the target date rather than remain alive cannot further increase the estimate. We do not need their individual withdrawal dates, the exact order of all deaths, or any data not reported publicly.

The conservative inequality only stops ruling out a reversal at 25 similarly affected withdrawals. It does not say that a reversal would actually occur at that number. In a more restrictive illustration, if the 15 were all censored before the first death, adding them to the survivor group while keeping the other 216 people's estimated rate unchanged gives about 47.0%.

## Median versus time survived

The trial reports medians of 18.5 and 10.3 months. Their difference is not the average time lived. Integrating the photographed survival curves **up to 12 months** gives about **10.4 versus 8.8 months** (a difference of roughly **1.6 months**). Through 18 months, the photographed curves suggest a difference of about 2.9 months, but only 12 and 11 people respectively remained at risk at that landmark. The integrations are approximate group-curve descriptions without confidence intervals, not new adjudicated endpoints. They use six tracing choices per curve and are independent of the analytic withdrawal bound.

This is not a comparison with other cancer therapies or treatment advice.

## Reproduce

Run `python3 bounds.py` using only the standard library. For the curve calculation, save the linked conference slide photograph as `HSDmorTbkAAkxpg.jpg` (2048×1156 pixels) and run `python3 curve.py` with NumPy, SciPy and Pillow. [Results](results.txt) give the tracing sensitivity and exact small risk-set checks of the bound. The photo is not mirrored. The paper is the primary source for the study and the presenters' slide for the public risk table and withdrawal note. This independent analysis has not been peer reviewed.
