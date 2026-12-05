# What determines the 3.4-year estimate in long-term tofersen follow-up?

**One late event among three people still under observation made the earlier-treatment group’s estimated median calculable.** This does not invalidate the event or show the treatment lacks benefit. It explains why a reported difference between two medians is not a reliable estimate of the extra time an individual can expect.

## The event behind the estimate

[Miller et al., Figure 2C and Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC12723595/#f2), and the [U.S. prescribing information, section 14](https://dailymed.nlm.nih.gov/dailymed/drugInfo.cfm?setid=81356b45-1cb7-4eef-88ea-e44cc18b47c5), report medians of 253.6 weeks for early treatment and 76.0 weeks for delayed treatment in the higher-neurofilament subgroup (38 and 16 participants). The endpoint is death **or** permanent ventilation, not death alone. This is a comparison of earlier and later initiation, not long-term treatment versus no treatment. The label cautions that the analyses are exploratory.

Two pixel-based readings of the [original high-resolution figure](https://cdn.ncbi.nlm.nih.gov/pmc/blobs/749f/12723595/9f646187e577/jamaneurol-e254946-g002.jpg) recover the final early-treatment step at about week 253.6, from **51.4% to 34.3%**. The Kaplan–Meier step multiplies the prior estimate by 1 − (events ÷ people at risk). The new-to-old ratio is about two-thirds. Figure 2C gives four people at risk at week 234 and two at week 260; among the corresponding integer possibilities, **one event out of three** is the only fit. Without that final step, holding earlier observations fixed, the plotted curve never falls to 50% and no early-treatment median is reached. This sensitivity check is not a proposal to remove the observed event.

The estimates did favor earlier treatment before that step: at week 192 the plotted probabilities of being alive without permanent ventilation were about 51% versus 29%. That is a descriptive reading, not a new adjusted estimate. In the faster subgroup the paper’s hazard ratio was 0.47 (95% CI 0.19–1.18); in the full randomized population neither arm reached a median for the composite outcome.

## A separate figure check

Since the faster and slower subgroups partition the overall population, the counts below the curves should add up. Visual transcription and an independent OCR reading of the printed figures agree on these mismatches:

| Group | Week | Printed overall | Slower + faster |
| --- | ---: | ---: | ---: |
| Delayed | 26 | 36 | 19 + 13 = 32 |
| Early | 78 | 47 | 31 + 23 = 54 |
| Delayed | 156 | 9 | 11 + 3 = 14 |

The printed overall delayed count also increases from 9 at week 156 to 14 at week 182; a risk set on a time-since-first-dose curve cannot increase. The subgroup sums show what the printed entries imply, not independent confirmation of exact participant counts or of what was used internally. These discrepancies do not occur in the reported subgroup counts at weeks 234 and 260 used in the late-step check.

## Reproduce

Run `python replay.py` with NumPy and Pillow. It fetches the published figure, checks the file hash, calibrates on printed axis rules, reads the final step by column and row, and checks the displayed risk-table arithmetic and compatible integer risk sets. [Recorded output](replay-output.txt). No individual trial records were used. This is an aggregate reproducibility and interpretation audit, not medical advice or a re-estimate of the trial’s clinical effects.
