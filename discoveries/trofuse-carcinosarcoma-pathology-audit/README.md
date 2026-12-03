# TroFuse-005: what the local carcinosarcoma result can establish

**The trial's overall survival result stands.** The published figures show more deaths by the 12-month snapshot in the treatment arm among participants whom local review classified as having carcinosarcoma. Assigning the four earlier-censored participants any possible 12-month outcome does not reverse that descriptive difference. But local and central pathology agreed on only 23 of those 48 participants. The released tables do not establish the direction of the survival difference for a centrally defined group.

This is an independent, exploratory audit of aggregate trial reporting, not a new trial analysis or a treatment recommendation. The figures below refer to the March 23, 2026 cutoff. No patient-level records, survival-curve pixel estimates, or inferred individual times are used. The 12-month numbers use the chart’s risk-table counting convention.

## 1. What the published risk tables establish

The Lancet's Figure 3A covers everyone randomized. Appendix Figure S5 excludes those classified locally as having carcinosarcoma. Subtracting the at-risk and cumulative-censoring rows gives the local subgroup. In each arm, deaths recorded by a risk-table snapshot equal starting enrollment minus the number still at risk and the cumulative number censored.

| Local carcinosarcoma at the 12-month snapshot | Sacituzumab tirumotecan | Physician's choice |
|---|---:|---:|
| Randomized | 27 | 21 |
| Still at risk | 2 | 8 |
| Censored by the snapshot | 2 | 2 |
| Recorded deaths | 23 | 11 |

If each earlier-censored participant is allowed to be either alive or dead at the snapshot, the **difference in crude mortality ranges from 23.3 to 40.2 percentage points higher** in the sacituzumab tirumotecan arm. These are bounds on the completed outcomes in these 48 observed participants, not a confidence interval or a causal estimate. Sampling uncertainty remains substantial. The trial's own exploratory overall-survival hazard ratio for this locally defined subgroup was 2.27 (95% CI 1.09–4.71).

## 2. What the pathology table does not establish

Appendix Table S4 reports 23 participants classified as carcinosarcoma by both reviews, 25 classified that way only by local review, and five classified that way only by central review. It does not report the central labels jointly with arm and survival.

Here are two **hypothetical label allocations**, not observed outcomes. Both keep 14 centrally classified participants in each arm, the same 23 locally and centrally concordant participants split 13/10 by arm, the same 1/4 centrally classified additions by arm, and the same outcome assignments for the additions (zero deaths in the treatment arm and two in the control arm). Both preserve the reported local subgroup counts and pathology agreement totals. Both classify the four earlier-censored local cases as alive at the snapshot for illustration.

| Compatible allocation | Deaths in central subgroup, sacituzumab tirumotecan | Deaths in central subgroup, physician's choice | Difference |
|---|---:|---:|---:|
| A | 9/14 | 12/14 | −21.4 percentage points |
| B | 12/14 | 9/14 | +21.4 percentage points |

Even the pooled number of deaths in the illustrated central cohort is the same. This demonstrates that the **reported margins do not determine the sign** in that cohort. It does not show that the sign actually reverses. It also does not establish that one pathology review is more accurate than the other.

## What would resolve it?

Report central-review histology by randomized arm, with the corresponding risk tables and outcomes, including the locally and centrally concordant subset. That would separate the effect of changing the case definition from the trial's already reported statistical uncertainty. Small subgroup sizes would still limit inference.

## Reproduce

Run `node replay.mjs` (no dependencies). The inputs are counts transcribed from Figure 3A and Appendix Figure S5, and agreement totals from Appendix Table S4. The script checks conservation, enumerates the nine possible combinations of arm death totals, and verifies both pathology allocations. The separate `python3 independent.py` check enumerates individual binary completions and independently verifies the two label witnesses. The audit has not been externally peer reviewed. AI assisted the analysis and write-up.

**Primary sources:** [Lorusso et al., The Lancet](https://doi.org/10.1016/S0140-6736(26)02099-4) · [Figure 3](https://ars.els-cdn.com/content/image/1-s2.0-S0140673626020994-gr3.jpg) · [Appendix, Figure S5 and Table S4](https://ars.els-cdn.com/content/image/1-s2.0-S0140673626020994-mmc1.pdf) · [Trial registration](https://clinicaltrials.gov/study/NCT06132958)
