# OCEANIC-STROKE: What the high-risk TIA counts identify about event timing

**Finding.** In the 648 participants who entered OCEANIC-STROKE after a high-risk transient ischemic attack (TIA), the published counts require more early recorded first events of *ischemic stroke or major bleeding* with asundexian and fewer later ones, whatever the unknown overlap between the two outcomes. Over the entire follow-up, the direction for this subgroup is not identified by the public marginals. These are descriptive count bounds from a small subgroup, not evidence that delaying or changing treatment is beneficial.

## Inputs

Use the [FDA integrated review](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2026/221291Orig1s000IntegratedR.pdf), Figure 6 (PDF page 56), §7.7.1 and Tables 55–57 (PDF pages 118–121). Figure 6’s full-follow-up stroke counts are also in the [investigators’ presentation, slide 18](https://www.phri.ca/wp-content/uploads/2026/02/M-Sharma-OCEANIC-STROKE-Primary-results-for-circulation.pdf#page=18).

| High-risk TIA subgroup | Asundexian | Placebo |
|---|---:|---:|
| Randomized | 323 | 325 |
| First ischemic stroke, early | 16 | 9 |
| First ischemic stroke, full follow-up | 26 | 33 |
| First major bleed, early | 7 | 0 |
| First major bleed, full follow-up | 11 | 4 |

The FDA reports that seven of 11 active-arm major bleeds fell within 90 days, whereas no placebo major bleed was observed within 200 days. Early stroke is anchored at randomization; safety tracks bleeding while treated through two days after the last dose. The protocol required first dose within four hours of randomization. These are near-aligned published phase bins, not a single fully ascertained common day-90 outcome. Table 56 reports 322 treated participants in the active TIA group and 325 placebo; counts are placed over the randomized 323 and 325 to describe the fraction with a *recorded* event. Neither the untreated participant nor unobserved off-treatment bleeds are assumed to have been event-free. Table 57’s subgroup counts match the full-analysis denominators despite its safety-population heading.

## Bounds allowing every feasible patient overlap

Let each participant have an early, late, or no recorded first event separately for each endpoint. Subtract early stroke counts from total stroke counts (10 and 24 later first strokes), and early from total major bleeds (4 and 4 later first bleeds). A person with both endpoints counts once, in the phase of their earlier recorded endpoint. For example, an early bleed followed by a late stroke contributes to the early union only. Within a phase we do not distinguish which event occurred first.

| Timing of first recorded endpoint of either kind | Asundexian | Placebo | Asundexian minus placebo |
|---|---:|---:|---:|
| Early | 16–23 of 323 | 9 of 325 | **+2.18 to +4.35 pp** |
| Later | 3–14 of 323 | 24–28 of 325 | **−7.69 to −3.05 pp** |
| Either phase | 26–37 of 323 | 33–37 of 325 | **−3.34 to +1.30 pp** |

The ranges are sharp given the reported counts: each extreme is realized by at least one feasible assignment of patients to the endpoint-timing categories. They are not confidence intervals. The first two rows use the original randomized denominators, not the shrinking sets of observed, event-free people at risk after day 90. Their endpoints also need not be reached simultaneously with one another.

**Clock sensitivity.** Even if all 11 recorded asundexian major bleeds are reassigned freely to either phase, holding both arms’ stroke timing and the observed absence of early placebo major bleeding fixed, the early contrast remains at least +2.18 points and the later contrast remains at most −0.88 points. This does not handle missing safety follow-up or change how trial endpoints were defined.

## How this fits the trial

The [trial’s registered results](https://clinicaltrials.gov/study/NCT05686070?tab=results) report an actual on-treatment stroke-or-major-bleeding composite for the overall safety population, 430/6,124 versus 529/6,130 (HR 0.817, 95% CI 0.720–0.928). That pooled result does not identify the timing or the combined effect in the high-risk TIA subgroup. The [original trial result](https://doi.org/10.1056/NEJMoa2513880) of fewer ischemic strokes in the full randomized population is unchanged. FDA reviewers already highlighted the small subgroup and early safety and efficacy signals. The new calculation identifies which directions follow even without knowing the individual overlaps. Different loss-to-follow-up patterns, exclusion of off-treatment bleeds, and chance remain possible explanations; these counts cannot show that the causal treatment effect switched at day 90.

Run `python3 check.py` to reproduce the bounds through enumeration and independent closed-form checks. This is an AI-assisted aggregate-data analysis, not independently peer reviewed or intended as treatment advice. No patient-level data are used or redistributed.
