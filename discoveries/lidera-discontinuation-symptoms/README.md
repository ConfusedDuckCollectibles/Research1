# What drove the lidERA discontinuation gap?

In lidERA, **81% of the observed difference in stopping treatment for adverse events was in stops with a musculoskeletal-pain code**. The difference in overall stops is real in the trial summaries. That finding does not establish lower symptom severity among everyone who stopped.

Sources: [Geyer et al., primary lidERA trial](https://doi.org/10.1056/NEJMoa2608669); [Bardia’s 2025 safety slides, p. 17](https://medically.gene.com/content/dam/pdmahub/restricted/oncology/sabcs-2025/SABCS-2025-presentation-bardia-giredestrant-v-standard-of-care-endocrine-therapy.pdf#page=17); [Hurvitz, SABCS 2026 RF8-5](https://sabcs.org/events/2026/rapid-fire-8/#panel-a91a6f62) and the [presenter’s cumulative-discontinuation slide](https://pbs.twimg.com/media/HZND7THXoAEPx31.jpg). The safety denominators are 2,060 patients receiving giredestrant and 2,074 receiving standard endocrine therapy (SOC); the slide specifies the same August 8, 2025 data cut as the primary presentation.

## 1. Recorded reason, not causal mediation

| Observed adverse-event stops | Giredestrant | SOC | SOC minus giredestrant, percentage points |
|---|---:|---:|---:|
| All adverse-event stops | 110 | 171 | 2.91 |
| Stops with a musculoskeletal-pain code | 33 | 82 | 2.35 |
| Stops without that code | 77 | 89 | 0.55 |

The last row subtracts people with the grouped pain code from all adverse-event stops. It does not add individually listed reasons, which can overlap. The resulting 81% is a decomposition of observed proportions among treated patients, not a fraction of biological benefit mediated by pain or a cause-specific hazard estimate.

## 2. Earliest interval, not a majority of stops

RF8-5’s prose says most adverse-event stops occurred in the first six months. Its cumulative slide shows **1.6% by six months versus 4.5% by 24 months** for giredestrant, and **2.8% versus 7.1%** for SOC. Interpreting those as cumulative percentages on the same within-arm basis, the respective six-month shares of the 24-month figures are **34.1%–37.1%** and **38.5%–40.4%**, allowing for every one-decimal rounding possibility. The first six months were the largest single six-month interval shown in each arm, but neither curve shows a majority of its first-24-month stops then. This calculation does not turn plotted rates into event counts or assume equal individual follow-up.

## 3. The symptom comparisons are sensitive to missing answers

Among people with a joint-pain severity response at an adverse-event stop, 17/59 versus 22/59 reported severe or very severe joint pain. Among overall-questionnaire respondents, 6/68 versus 11/65 reported being very much bothered by side effects. RF8-5 reports 96 versus 110 people in the questionnaire completion denominators, distinct from the safety counts of 110 versus 171 adverse-event stops. The published summaries do not supply an individual-level crosswalk. The following arithmetic applies only to **the reported questionnaire completion cohorts**, not everyone in the safety analysis or everyone randomized.

| Symptom at discontinuation | Observed respondent difference, giredestrant minus SOC | Range in reported questionnaire cohort if only questionnaire noncompleters are unknown |
|---|---:|---:|
| Severe or very severe joint pain | −8.5 percentage points | −43.2 to +26.9 |
| Very much bothered by side effects | −8.1 percentage points | −44.7 to +25.4 |

For joint pain, the table first makes the favorable-for-information assumption that all completed questionnaires without that item count as not severe, so it does not have to treat skipped items as missing. It then lets only the whole-questionnaire noncompleters vary. The extremes can be attained by assigning all unknown responses in each arm to opposite categories. As simple tipping examples, if no SOC noncompleters had the symptom, **three** additional severe pain reports or **four** additional reports of high bother among giredestrant noncompleters would reverse the respective advantage in the reported questionnaire cohort. These are sensitivity scenarios, not estimated symptom rates or claims about which patients had them.

The patient-reported comparisons are descriptive and selected after randomization by who stopped and who answered. These checks do not change the randomized invasive disease-free survival finding or the observed lower overall adverse-event discontinuation proportion.

## Reproduce

Run `python bounds.py` and `node bounds_alt.mjs`. Both use only the printed aggregate inputs and enumerated missing-response assignments. No participant records or slide images are included. This secondary audit is not externally peer reviewed and is not a treatment recommendation.
