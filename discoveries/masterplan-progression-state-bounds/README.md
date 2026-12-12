# MASTERPLAN: what held up when outcomes after censoring were left unknown?

**In this small randomized pancreatic-cancer trial, the survival advantage at 12 and 18 months cannot be erased just by assigning different outcomes to people censored before those times.** The published curves put the extra time alive mainly before recorded progression. That is a description of the trial, not proof that better local control caused longer survival.

## Source and scope

[Oar et al., MASTERPLAN, Lancet Oncology](https://doi.org/10.1016/S1470-2045(26)00532-2) randomized 74 people with high-risk localized pancreatic cancer to chemotherapy plus stereotactic body radiotherapy (49) or chemotherapy alone (25). This open-label phase 2 trial stopped below the originally planned 120. Its primary result was the 12-month incidence of local or regional recurrence/progression (20.2% versus 52.0%). This post hoc, aggregate-only audit uses [Figure 2](https://ars.els-cdn.com/content/image/1-s2.0-S1470204526005322-gr2_lrg.jpg), [Figure 3](https://ars.els-cdn.com/content/image/1-s2.0-S1470204526005322-gr3_lrg.jpg), and [supplementary Appendices 4, 11 and 14](https://ars.els-cdn.com/content/image/1-s2.0-S1470204526005322-mmc1.pdf). The figures mark time from randomization, but the final plan specifies chemotherapy start for participants who began chemotherapy before randomization. Times below use the trial's analysis clock.

## 1. Bounds that do not assume censored people would fare like people still followed

At each printed time, let N be arm size, R the number still at risk, and C the cumulative number censored. On the risk table's counting convention, the fraction without the endpoint is at least R/N (all censored people had reached that endpoint by then) and at most (R+C)/N (none had). An edge event on a printed tick is interpreted according to the risk-table convention. Subtract the least favorable endpoints across the arms to get a lower bound on the gap; reverse the assignments for the upper bound. Subtract progression-free survival (PFS) from overall survival (OS) within each arm to bound the fraction alive after progression, while enforcing PFS ≤ OS. The checker compares this interval arithmetic against explicit enumeration of feasible integer *marginal* counts. It does not infer which individuals were censored on both endpoints; joint data could tighten the intervals.

| Horizon | Alive: gap in percentage points | Alive without progression: gap | Alive after progression: gap |
| --- | ---: | ---: | ---: |
| 12 months | +11.51 to +15.59 | +26.94 to +31.02 | −19.51 to −11.35 |
| 18 months | +17.06 to +37.31 | +18.61 to +30.78 | −13.71 to +18.69 |

For example, at 18 months 26 of 49 were still followed and alive in the radiation arm. The control arm had 7 still followed and alive and 2 censored, so even allowing those 2 to be alive gives at most 9 of 25. This is a sensitivity bound on these particular trial participants, **not a confidence interval**. It does not remove sampling uncertainty, endpoint misclassification, or bias from other sources.

## 2. Where the extra observed time was spent

Integrating the published Kaplan–Meier curves gives the approximate mean number of months spent alive and alive without progression up to a fixed horizon. Their difference describes time spent alive after progression, averaged across the entire trial arm, not just across patients who progressed.

| Horizon | Extra time alive | Extra time alive without recorded progression | Difference in time alive after recorded progression |
| --- | ---: | ---: | ---: |
| 12 months | +1.75 months | +2.92 months | −1.18 months |
| 18 months | +3.30 months | +4.44 months | −1.14 months |

Numbers are separately rounded. The differences changed by less than 0.05 month across three digitization settings; this checks image-reading sensitivity, not statistical uncertainty. The local recurrence/progression gap at 12 months (31.8 points) is similar in size to the gap in risk of progression or death digitized from Figure 3 (about 28.9 points). This is consistent with a large early contribution from local control, but the endpoints have different eligibility and censoring rules. Subtracting them does **not** estimate a distinct distant-failure curve. Appendix 4 reports 16/49 versus 8/25 competing events over all observed follow-up, not at a common 12-month horizon. These checks establish neither the mechanism of survival separation nor a confirmatory mortality or distant-disease benefit.

## 3. One risk-table label needs clarification

In the publisher's Figure 2, the control row at month 12 prints **31 (1)**. Only 25 people were assigned to that arm. The replay checks the cropped label independently via OCR; the preceding and following risk counts are 6 and 3. The audit does not infer a corrected count or conclude that the plotted primary endpoint itself is wrong. The exact bounds above use **Figure 3**, not this label.

## Replay

Requires Python 3 with NumPy ≥2 and Pillow. Poppler (`pdftotext`) and Tesseract enable the optional text and OCR checks. Run `python -B replay.py` in this directory. The script downloads and verifies the three publisher inputs (or accepts a local cache path as its argument). No publisher images, PDFs, or patient records are redistributed here. See [results.txt](results.txt) for an example run. Figure 3 risk-table values are manually transcribed in [bounds.py](bounds.py); checking that transcription against the publisher is part of any independent replication.

## Follow-up: recovering the 12-month locoregional counts

The supplementary subgroup curves and the main figure both imply **9 recorded local or regional first events among 49 people assigned to SBRT, versus 13 among 25 controls**, by the 12-month tick on the published analysis clock. This is an observed first-event count, not a reinterpretation of the adjusted hazard ratio. [Appendix 1 curves and Appendix 4 table](https://ars.els-cdn.com/content/image/1-s2.0-S1470204526005322-mmc1.pdf) yield the counts independently in two ways: by replaying the PDF's curve jumps, and by using the displayed incidence estimates and censor counts to bound how many events an Aalen–Johansen curve can represent.

| Baseline clinical classification | Assigned SBRT: local first, competing first, censored | Control: local first, competing first, censored |
| --- | ---: | ---: |
| Potentially operable | 6, 7, 4 | 9, 4, 0 |
| Inoperable | 3, 3, 5 | 4, 3, 1 |
| Pooled appendix rows | 9, 10, 9 | 13, 7, 1 |

Distant-first progression or death before local recurrence counts as a competing event; synchronous local and distant progression can count as a local event under the trial definition. Using the larger censor count printed in the appendix, **even if all nine censored SBRT participants had an otherwise unrecorded local first event by month 12 and no censored controls did, the gap would still favor SBRT by 15.27 percentage points** (18/49 versus 13/25). This is an outcome-completion bound for this sample, not a confidence interval or a claim about statistical significance under every completion.

The observed competing-event fraction was also lower in the SBRT arm in the appendix (10/49 versus 7/25). The main figure gives the same direction if its valid flanking control risk counts, 6 and 3, bracket the true month-12 risk count: 9/49 versus between 5/25 and 8/25. So the observed first-event difference was not accompanied by a greater *fraction* of patients assigned to SBRT recording a competing event first. That does not identify what would have happened without competing events, establish a survival mechanism, or rule out differences in timing or detection. If the question is local recurrence **regardless of whether distant disease was documented first**, individual follow-up is missing. It would take at least 17 extra SBRT local events among the 19 censored or competing-first appendix slots, with none added to controls, to overturn the crude direction. Counting deaths among those slots is deliberately conservative; deaths cannot be followed by recurrence.

The [main Figure 2](https://ars.els-cdn.com/content/image/1-s2.0-S1470204526005322-gr2_lrg.jpg) and the pooled subgroup risk tables differ at other ticks too. At 12 months the SBRT arm shows 23 at risk and 8 censored in the main figure, versus 21 and 9 when subgroup rows are summed. The control subgroup rows sum to 4 at risk and 1 censored, but **4 is not a verified correction** for the invalid main-figure label. We do not know whether chart construction, time handling, or a different convention explains the discrepancies.

Replay the follow-up with `python -B recurrence_bound.py` (Python 3 and PyMuPDF). The script verifies the publisher PDF and does not redistribute it. See [example output](recurrence_results.txt). This aggregate audit has not been independently peer reviewed.
