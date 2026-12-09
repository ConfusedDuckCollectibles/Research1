# What drove the CARDIO-TTRansform subgroup result?

Among participants already taking a transthyretin stabilizer, **105** people assigned to eplontersen had at least one counted event, compared with **107** on placebo. Yet the drug arm had **38 more total events**. Subtracting one event per person affected shows why: there were **104 events beyond the first**, versus **64** on placebo. The excess came entirely from additional events among people already counted, not from more people having a first event.

These are observed counts through week 140 in a randomized heart amyloidosis trial. The primary endpoint was the total burden of qualifying cardiovascular clinical events and cardiovascular deaths. An event beyond the first is another event in the composite, not necessarily a second hospitalization. The full trial did not show a statistically significant effect on its primary endpoint.

| Baseline stabilizer | Arm | Participants | At least one event | All events | Events beyond the first |
|---|---|---:|---:|---:|---:|
| No | Eplontersen | 305 | 105 | 172 | 67 |
| No | Placebo | 308 | 124 | 221 | 97 |
| Yes | Eplontersen | 410 | 105 | 209 | 104 |
| Yes | Placebo | 409 | 107 | 171 | 64 |

The primary report gives the overall and baseline-stabilizer counts, so the numbers of people with events in the no-stabilizer group follow by subtraction. Measured as between-arm differences per 100 participants, this decomposition attributes **19.24 of the 24.53 events per 100** separating the two subgroups to events beyond the first (78.5%). This is an arithmetic breakdown of the *crude additive contrast*, not a decomposition of the published adjusted interaction statistic. The percentages with any event in the baseline-stabilizer group were 25.6% and 26.2%; the unadjusted odds ratio-of-ratios for any observed event across the two subgroups is 1.25 (nominal Wald interval 0.79–1.96). That count comparison ignores censoring and is not a formal time-to-first-event analysis.

## Is there just more time in which to record events?

The [subgroup paper](https://www.nature.com/articles/s41591-026-04670-6) discusses longer survival as one possible contributor. We checked what **longer aggregate follow-up alone**, at a common crude event rate, could do. Figure 1 reports the size of the recurrent composite endpoint's risk set every ten weeks. With no delayed entry or re-entry into the displayed risk set, person-weeks in each interval are bounded by ten times the closing and opening counts. Summing those bounds gives:

| Baseline stabilizer | Eplontersen person-weeks | Placebo person-weeks | Bound on crude event rate ratio |
|---|---:|---:|---:|
| No | 38,000–38,770 | 36,730–37,710 | 0.737–0.772 |
| Yes | 53,040–53,700 | 50,940–51,780 | 1.159–1.193 |

In the baseline-stabilizer subgroup, the largest possible crude exposure ratio is 1.0542, whereas the event count ratio is 209/171 = 1.2222. Giving the eplontersen arm that maximum exposure advantage and applying the crude placebo rate would account for at most about 180 of the 209 observed events. That leaves about **29 events above the equal-rate, extra-time explanation**. This comparison does not rule out differential survival changing *who* remains at risk, time-varying risks, informative censoring, chance, or a different treatment effect among people with recurrent events. It does not show that the combination causes harm.

The trial randomized eplontersen, not baseline stabilizer use. Roughly 57% of those not taking a stabilizer at baseline started one by week 160, so that subgroup is not a clean test of sustained monotherapy. Neither this audit nor aggregate risk sets can identify the causal effect of adding or stopping a stabilizer.

## Sources and replay

- [Primary NEJM report, Table 2 and Figure 2](https://doi.org/10.1056/NEJMoa2608510); [public institutional PDF](https://flore.unifi.it/bitstream/2158/1486594/1/NEJMoa2608510.pdf).
- [Nature Medicine subgroup analysis, Figure 1](https://www.nature.com/articles/s41591-026-04670-6#Fig1); [publisher PDF with the printed risk counts](https://www.nature.com/articles/s41591-026-04670-6_reference.pdf).

Run `python check.py` with standard Python. To check the transcriptions as well, convert the two public PDFs using `pdftotext -layout`, and run `python check.py primary.txt secondary.txt`. The checker also computes the exposure bounds two ways: directly from opening/closing risk sets and independently from the lost time implied by departures.
