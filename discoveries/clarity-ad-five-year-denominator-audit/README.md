# What do the five-year lecanemab percentages count?

**Finding.** The reported rise from 56% to 62% with improved cognitive-and-function scores between years four and five is compatible with **no change in category for anyone observed at both visits**. The number with an improved score fell from 20 to 18 while the number assessed fell from 36 to 29. This does not show that follow-up selection caused the rise. It shows that the published totals cannot establish that more people improved as treatment continued. In contrast, at 18 months the direction of the improvement difference between the two randomized groups in this small subgroup survives even if every unobserved score is assigned against lecanemab.

## Reconstructing the denominators

The rates below are for the optional low-tau subgroup. “Improved” means a better Clinical Dementia Rating–Sum of Boxes (CDR-SB) score than at baseline. “No decline” includes improvement and unchanged scores. Neither means cure, a change of formal diagnosis, or clinically meaningful improvement for every individual. The counts are the unique integers consistent with the printed whole-percent rates and denominators under ordinary rounding, not new patient records.

| Visit and starting arm | Figure baseline N | Assessed | Improved | Unchanged | Worse |
|---|---:|---:|---:|---:|---:|
| 18 months, lecanemab | 70 | 50 | 30 | 8 | 12 |
| 18 months, placebo | 71 | 58 | 16 | 16 | 26 |
| 48 months, lecanemab | 70 | 36 | 20 | 5 | 11 |
| 60 months, lecanemab | 70 | 29 | 18 | 1 | 10 |

Sources: [Eisai/Biogen five-year release, Figure 2](https://media-us.eisai.com/image/EisaiImage2_111626.png); [BioArctic's CTAD slide](https://www.bioarctic.com/sv/wp-content/uploads/sites/4/2022/11/BioArctic-Q3-presentation.pdf#page=15); [48-month conference abstract](https://pmc.ncbi.nlm.nih.gov/articles/PMC13528765/) reports 56% improved and 69% with no decline.

### What changes if you count everyone shown at baseline?

- **Five years:** 18/29 (62.1%) improved among those with a reported score. In the 70-person baseline group, the reported scores establish that at least 18 (25.7%) met the definition; with 41 statuses unreported, 59 (84.3%) is the arithmetic ceiling. A strict majority would require at least 18 of those 41 to meet the definition. “No decline” is 19/29 among those assessed and is bounded by 19–60 of 70 (27.1%–85.7%) on the same basis. These bounds treat unreported statuses as unknown: they are not imputations, estimates for deceased participants, or confidence intervals. The aggregates do not say why scores are not reported.
- **Years four to five:** A simple hypothetical record fits both visits: keep 18 improved, one unchanged, and ten worse participants in their respective categories; remove two improved, four unchanged, and one worse record from the 48-month table. This is an existence proof, not a claim that these were the actual people who stayed or left. The released totals do not link individuals across visits.
- **18 months:** Assign all 20 unreported lecanemab scores as not improved and all 13 unreported placebo scores as improved. The baseline-group rates would still be 30/70 versus 29/71, a **2.01 percentage-point** advantage. The other extreme gives a 48.89-point advantage. This is a missing-outcome check of the direction in the figure's subgroup, not an inference about statistical significance, a trial-wide result, or a comparison maintained beyond month 18. The broader “no decline” difference can reverse under the corresponding assignments (−9.09 to +37.79 points).

## The reported progression reductions are a different comparison

The [five-year progression analysis](https://biogen.gcs-web.com/node/31156/pdf#page=1) used an external Alzheimer's Disease Neuroimaging Initiative (ADNI) cohort, not the randomized placebo group, and the release says missing values in this analysis were imputed using control data. The following arithmetic applies to the *displayed cumulative percentages*, not to the separate 36% and 49% estimates if those use another time-to-event measure.

| Progression endpoint | Lecanemab vs external ADNI at five years | Gap | Relative difference from these risks | Separately reported reduction |
|---|---:|---:|---:|---:|
| To the next stage | 61.9% vs 77.5% | 15.6 points | 20.13% | 36% |
| To moderate or severe dementia | 31.0% vs 48.7% | 17.7 points | 36.34% | 49% |

Relative difference here is (comparison risk − lecanemab risk) divided by comparison risk. Allowing for display rounding gives 20.01%–20.25% for the first row and 35.25%–37.44% for the second, even if 31% was rounded to the nearest whole percent. The 36% and 49% figures therefore should not be read as the ratios of the displayed five-year risks. The public release does not identify their estimand clearly enough to reproduce it; a hazard ratio or adjusted measure can differ from a five-year risk ratio. The arithmetic discrepancies have also been noticed separately (for [the first row](https://www.pwservice.tokyo/category/news/%E4%BA%BA%E5%B7%A5%E7%9F%A5%E8%83%BDai/) and [the second](https://www.fairsonline.org/lecanemab-five-year-data-show-619-progressing-vs-775-adni)); it is not the original contribution of this audit.

A related terminology issue appeared in the [36-month paper, section 3.3](https://doi.org/10.1002/alz.70905): it paraphrased HR 0.704 as a roughly 30% reduction in *time* to worsening. A hazard ratio compares event rates among people who have not yet had the event; 1−0.704 is 29.6% on that rate scale, not a percentage change in months or in fixed-horizon probability. [Cigna's policy, p. 2](https://chk.static.cigna.com/assets/chcp/pdf/coveragePolicies/pharmacy/ip_0547_coveragepositioncriteria_lecanemab.pdf#page=2) and [CareSource's Michigan policy, p. 1](https://www.caresource.com/documents/mich-mi-policy-pharmacy-leqembi-20260501.pdf#page=1) repeat the time wording. The study text describes the contrast as early versus delayed start; the [author's later reply](https://doi.org/10.1002/alz.71485) describes the Figure 5 statistic as lecanemab versus ADNI and says it would have been better to omit it from a descriptive analysis. These are reasons to clarify the estimate, not evidence that the reported hazard ratio is numerically wrong.

**What remains established:** The [original 18-month randomized trial](https://pubmed.ncbi.nlm.nih.gov/36449413/) found less average worsening on CDR-SB with lecanemab (adjusted difference −0.45 points, 95% CI −0.67 to −0.23). This audit does not dispute that benefit, estimate five-year effectiveness, or give treatment advice.

Replay with `node replay.cjs` or `python3 independent.py`. Both use only public aggregate figures. To resolve the uncertainty behind the later percentages, publish visit linkage and the number eligible, alive, observed, and not observed in the baseline subgroup; report the exact five-year progression estimands and model separately from fixed-horizon risks.
