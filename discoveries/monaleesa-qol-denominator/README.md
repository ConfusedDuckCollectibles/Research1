# Reconciling who entered the pooled MONALEESA quality-of-life analysis

The December 2026 pooled analysis of quality of life with ribociclib refers to 819 of 1,153 participants in its ribociclib arm and 709 of 913 in its control arm. Those percentages, 71.0% and 77.7%, use **everyone randomized in the three parent trials** as their denominators. The parent-trial reports let us reconstruct the narrower cohort the paper says it analysed. Its arm counts match **all 819 and 709 participants** eligible under the two study restrictions. The apparent 6.6-percentage-point difference is therefore not evidence that one arm lost more eligible participants at entry to the analysis.

| Parent trial and analysis cohort | Ribociclib | Control |
|---|---:|---:|
| MONALEESA-2, all first-line participants | 334 | 334 |
| MONALEESA-3, first-line subgroup only | 237 | 128 |
| MONALEESA-7, aromatase inhibitor subgroup only | 248 | 247 |
| **Reconstructed eligible and reported analysed** | **819** | **709** |

Separately, the randomized counts outside the target cohort are 247 versus 114 from the rest of MONALEESA-3, and 87 versus 90 from MONALEESA-7's tamoxifen subgroup. Those add to exactly the reported difference of 334 versus 204 between all randomized and analysed. This is an aggregate reconciliation, not a patient-by-patient validation or proof of complete baseline questionnaire data. The analysis risk set at time zero also has 819 and 709.

## What the match does not fix

Questionnaire availability **during follow-up** is a different question. The pooled paper censored participants at their last qualifying assessment under specified circumstances. By month 24, 326 and 188 participants were still being followed without the qualifying event. Even if every recorded event over *all* follow-up had happened by month 24, at least 206 (25.2%) and 272 (38.4%), respectively, would already have been censored. These are separate lower bounds, not a comparison of actual censoring rates and not counts of missing questionnaires. And the time-to-deterioration endpoint includes death, so it does not by itself identify a symptom effect separate from survival. Nothing here recalculates the reported hazard ratio or changes the evidence for a treatment's benefits.

Run `python3 check.py` to reproduce the aggregate calculations. Sources: [Fasching et al., pooled analysis and Figure 1](https://doi.org/10.1001/jamanetworkopen.2026.44862); parent data for [MONALEESA-2](https://doi.org/10.1056/NEJMoa2114663), [MONALEESA-3 first-line](https://pmc.ncbi.nlm.nih.gov/articles/PMC10469877/), and [MONALEESA-7 by endocrine partner](https://pmc.ncbi.nlm.nih.gov/articles/PMC9377723/), with the [FDA NSAI table](https://www.accessdata.fda.gov/drugsatfda_docs/label/2026/209092s027lbl.pdf#page=27) as a cross-check. This AI-assisted methods note is not externally peer reviewed.
