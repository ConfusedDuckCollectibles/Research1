# Can starting earlier explain higher HPV series completion?

**Yes, as a compatibility check.** One shared waiting-time model for the two study groups matches their published **binned completion curves within 1.5 percentage points** from ages 9 to 14. It uses only the observed differences in when the groups started. This shows that an additional change in follow-through after initiation is not needed to reproduce most of the reported timing and completion gap. It does **not** show that starting sooner was the only mechanism, or contradict the trial finding that more children completed the series by age 13.

## Source and question

A [31-practice cluster randomized trial in JAMA](https://doi.org/10.1001/jama.2026.25893) reported that 61.7% had completed the series by age 13 under the earlier-start policy, versus 45.1% under the comparison policy. The study randomized a practice policy, not a child's actual age at vaccination. Figure 2 gives separate age curves for first vaccination and completion, allowing a check of whether the completion difference requires a change in post-initiation behavior.

## Shared-delay check

For each group, take the age-specific initiation curve and add the same independent, illustrative delay: 75% mass at one year, 9% at two years and 10% at three years. The remaining 6% can be assigned a delay beyond the displayed follow-up. In each arm the modeled completion curve is the weighted sum of that arm's initiation curve shifted by the three delays. These weights are a deliberately simple compatibility witness, not measurements or estimates of when individual children received shots.

At the first displayed plateau after age 13, the witness gives 61.4% versus 44.3%, close to the digitized 61.6% versus 45.1%. Across both curves from ages 9 to 14, the largest gap between observed and modeled **interval averages** was 1.48 points or less in two extraction methods and at all three chosen interval widths (0.05, 0.10 and 0.20 years). We average within intervals so that tiny alignment differences between raster stairs are not treated as clinical changes. This is a descriptive fit to age curves, not a statistical equivalence test. It does not resolve eventual lifelong uptake, identify which individuals completed under each policy, or independently verify the Kaplan–Meier assumptions.

## What the age-13 marginals do say

The published initiation percentages by 13 are 77.2% and 67.0%. Subtracting the completed percentages gives 15.5% and 21.9% who are estimated to have started but not finished by 13. Thus the roughly 16.6-point completion difference consists of a 10.2-point initiation difference and a 6.4-point reduction in this partial category (calculated using rounded published percentages).

Under the additional assumption that the earlier policy does not prevent anyone from starting by 13, the 67.0% who would start under usual care are the always-start group. At most 10.2% of all children are new starters under the earlier policy, so at least 61.7% − 10.2% = 51.5% of all children under that policy are completing always-starters. Under usual care, completers must all be in the always-start group, accounting for 45.1% of all children. The resulting within-group contrast is bounded between 9.6 and 24.8 percentage points **at the printed point estimates**, not a confidence interval. If some children would start by 13 only under usual care, the positive lower bound survives only below 6.4% of all children, at those same estimates.

These calculations describe completion by a fixed birthday. They are entirely compatible with unchanged post-initiation behavior if earlier starters simply had more time to finish. Distinguishing that explanation from changed follow-through would require linked start-to-completion intervals, or a design that separately varies timing and support after initiation. Neither vaccination advice nor a new estimate of cancer risk follows from this check.

## Replay

Run **python replay.py** with NumPy and Pillow. It downloads the public Figure 2 PNG (or accepts it as a local argument), verifies its SHA-256, extracts the curves twice and replays the fixed mixture. No participant records, figures or manuscript text are redistributed. Not externally peer reviewed.
