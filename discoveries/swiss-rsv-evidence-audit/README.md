# Checking trial inputs in the Swiss RSV cost-effectiveness assessment

**Finding.** In the Swiss federal assessment, two MELODY rows count infants whose outcomes needed statistical estimation alongside infants with recorded events. Separately, the assessment and its 2026 journal companion label a HARMONIE model input as a 180-day hazard ratio, but the cited trial figure reports the matching value and interval for a first-season incidence rate ratio in infants aged three months or younger. These are source reconciliation findings, not a new evaluation of either prevention option.

## 1. MELODY: recorded outcomes versus missing outcomes

The [Swiss assessment](https://www.bag.admin.ch/en/the-use-of-rsv-vaccination-in-pregnant-women) (full report §§7.2.4.2 and 7.2.4.6, Tables 16–17) prints the following full-cohort counts. The [sponsor's EU trial registry](https://www.clinicaltrialsregister.eu/ctr-search/trial/2019-000114-11/results) has separate rows for observed events and participants requiring imputation. Compare the two 150-day endpoints marked **All Subjects**, not the smaller primary cohort. The denominators are 2,009 nirsevimab and 1,003 placebo throughout.

| 150-day endpoint | Swiss report count | Registry observed | Registry requiring imputation |
|---|---:|---:|---:|
| Hospitalized for RSV-related lower respiratory tract infection | 40 vs 38 | 9 vs 20 | 31 vs 18 |
| Medically attended RSV-related lower respiratory tract infection | 55 vs 71 | 24 vs 54 | 31 vs 17 |

In both rows and arms, the printed count exactly matches the observed count plus the number whose outcome required imputation. This is a reproducible numerical match, not a claim about how the extraction was made. [CDC's evidence tables 3a and 3b](https://www.cdc.gov/acip/grade/nirsevimab-season1-rsv-infants-children.html) independently confirm the observed values and distinguish them from the fitted estimates. This difference matters to anyone reusing the counts. For hospitalization, naive arithmetic on the printed counts gives a 47.45% relative reduction, compared with 77.53% on the observed counts divided by full randomized denominators. Neither calculation reproduces the trial's adjusted 76.84% estimate, which uses multiple imputation. The Swiss report prints that fitted estimate separately.

## 2. HARMONIE: season cutoff versus fixed follow-up

The [first-season HARMONIE publication](https://doi.org/10.1056/NEJMoa2309189) reports 11/4,037 versus 60/4,021 for RSV hospitalizations and 5/4,037 versus 19/4,021 for very severe RSV hospitalizations. These are the counts used in Swiss report Table 16 and §7.2.4.7 (ICU section), where the descriptions assign them to day 181. The later [fixed 180-day HARMONIE publication](https://doi.org/10.1016/S2352-4642(25)00102-6) instead reports 12/4,038 versus 68/4,019 and 6/4,038 versus 24/4,019. These are different analyses of the same trial, not independent samples or discrepant trial results.

## 3. The input to the economic model

Swiss report §8.1.7.2.2 and [Bainbridge et al. (2026), §2.3.4](https://doi.org/10.1007/s40258-026-01063-1) use a multiplier of 0.104 for nirsevimab against RSV hospitalization. They describe it as a hazard ratio based on 180 days of follow-up. Their specific efficacy and confidence interval (89.6%, 73.8–96.8%) match [Drysdale et al., Figure 2, p. 2431](https://openaccess.sgul.ac.uk/115949/1/nejmoa2309189.pdf#page=7) for infants aged three months or younger at randomization. The caption specifies one minus an **incidence rate ratio during the RSV season**. The same point estimate appears in the France result, but with a different interval. The 180-day result for the same age band is 90.30% (75.82–96.98%) in [Munro et al., Figure 3](https://eprints.soton.ac.uk/504209/1/PIIS2352464225001026.pdf), also based on incidence rates.

Using the youngest subgroup as a proxy for newborns may be reasonable. The issue is its stated window and statistical measure. For scale only, substituting the published same-age 180-day **rate multiplier** of 0.097 for 0.104 changes the input by −0.007, or −6.73% relative to the original multiplier. This is not an estimate of a hazard ratio. Under simple fixed coverage of 84.6%, the one-step mixture of covered and uncovered participants would move from 0.241984 to 0.236062 before waning. This is only arithmetic on an input, not a replay of the monthly model. The journal paper reports that its own one-at-a-time sensitivity checks did not reverse the direction of its cost difference versus nirsevimab; those checks do not show the impact of this particular provenance change on costs and health outcomes together.

## Reproduce and interpret

Run `node replay.cjs > /tmp/rsv-audit.json` and compare with [expected.json](expected.json). The replay uses only the reported aggregate counts and model input; no personal data or third-party tables are bundled. The 150-day cohort counts and labels were cross-checked against both the registry and CDC, and the follow-up comparison against the two primary trial publications. A targeted search through 28 November 2026 did not find a correction to the cited Swiss artifacts.

The audit does not establish a change to the trial findings, economic model conclusions, reimbursement, or care. We did not obtain and rerun the original economic workbook. AI-assisted reproducibility note; not externally peer reviewed.
