# What drove the five-year benefit in the CHALLENGE exercise trial?

The randomized CHALLENGE trial found that people offered a structured exercise program after treatment for colon cancer were more likely to be alive without a cancer recurrence or a new cancer at five years: **80.3% vs. 73.9%**. That benefit is not in dispute. The public totals do not tell us how much of the five-year gap came from fewer returns of the original colon cancer versus fewer new cancers. Exact synthetic examples show that either can account for almost all of the same gap.

## What the trial reported

The [trial paper](https://doi.org/10.1056/NEJMoa2502760) enrolled 445 people in the exercise group and 444 in the health-education group. The primary endpoint was time to the first qualifying event: colon cancer recurrence, a new primary cancer, or death. Figure 2A reports the five-year gap as 6.4 percentage points (95% CI 0.6–12.2); this is a time-to-event estimate, not the crude ratio of all recorded events. Table 3 reports 93 versus 131 participants with any qualifying event by data cutoff. It also lists 65 versus 81 with a recurrence, 23 versus 43 with a new cancer, and 6 versus 8 who died without recorded recurrence or new cancer. These last three rows sum to one more patient per arm than the composite. Under the reported patient-count and disjoint death-without-cancer definitions, that leaves one overlapping cancer record per arm. The witnesses put recurrence first in each overlap; they do not assume the real overlap happened in that order.

Earlier [commentary](https://pmc.ncbi.nlm.nih.gov/articles/PMC13694785/) already distinguished the all-follow-up recurrence and new-cancer counts. This audit asks a different question: **do those totals identify the composition of the specifically five-year difference?**

## Two different explanations fit the same summary

We construct one disease-free event/censoring schedule per arm, with the **same annual counts at risk as the paper** and survival probabilities within 0.15 percentage point of the Figure 2A lines read at the yearly tick marks. At five years the synthetic probabilities independently round to the printed 80.3% and 73.9%. At all follow-up the schedules have exactly 93 and 131 first events. No real participant times are reconstructed. We then change only the labels of those events, holding both schedules fixed and preserving all reported full-follow-up component patient counts.

The table gives the differences in five-year cumulative incidence for each first event; positive means that event was more frequent in health education. The entries sum to the same 6.40-point difference in every row. In the second example, the cumulative incidence of first recurrence by five years actually favors health education slightly, even though the exercise arm still has fewer recurrences by the study cutoff.

| Synthetic assignment of first-event labels | Colon cancer recurrence | New cancer | Death before either | Composite gap |
|---|---:|---:|---:|---:|
| The gap is mostly recurrences | +6.27 | +0.07 | +0.06 | +6.40 |
| The gap is mostly new cancers | −0.35 | +6.69 | +0.06 | +6.40 |

For example, the first label assignment has 50 vs. 76 people with a first recurrence within five years and 22 vs. 22 with a first new cancer. In the second it is 65 vs. 65 with first recurrence and 7 vs. 33 with first new cancer. A slightly modified valid assignment even gives more observed first recurrences in the exercise arm by five years (65 vs. 64). These are counterexamples for identification, not estimates of what happened. An event's contribution to the cumulative risk depends on when it occurs and how many people are still being observed, so matching cause counts alone would not reproduce the percentages.

## What it does and does not establish

The published randomization supports the **combined** disease-free survival result. This audit neither disputes that result nor estimates recurrence-specific treatment efficacy. It does not reproduce the adjusted Cox model, overall-survival curve, or individual relapse histories; the witnesses target the reported disease-free totals, risk sets, and plotted survival summaries. Reporting five-year competing-risk cumulative incidences by first event, with uncertainty intervals and a clear rule for simultaneous events, would settle how the **observed** composite gap decomposes. That would still not by itself identify a biological mechanism or provide personalized treatment advice.

## Verify

Run `python3 witness.py` for exact rational construction, and `node independent.cjs` for an independent sequential event-by-event replay. No packages, downloads, or patient data are needed. Source inputs: [Courneya et al., Figure 2A and Table 3 in the public full paper](https://www.icm.unicancer.fr/sites/default/files/resources/Docs%20%C3%A0%20t%C3%A9l%C3%A9charger/Publication%202025%20CHALLENGE.pdf#page=10). Annual curve points were read from the PDF vector strokes at the yearly ticks; the stated numerical tolerance is a target for the synthetic examples, not a sampling interval. The printed five-year probabilities were used directly, not read from the pixels.
