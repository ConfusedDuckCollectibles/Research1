# TroFuse-005: a strong local-histology signal, but no central-histology result

The randomized [TroFuse-005 trial](https://pubmed.ncbi.nlm.nih.gov/42933460/) reported longer overall survival with sacituzumab tirumotecan than with physician’s-choice chemotherapy in its full endometrial-cancer population. The overall hazard ratio was 0.68 (95% CI 0.55–0.84). The published forest plot pointed in the opposite direction for 48 patients classified **locally** as having carcinosarcoma. We reconstruct what the public tables establish about that small group, including a result that cannot be recovered for the **centrally** classified group.

## What the local classification shows

Subtract the locally noncarcinosarcoma risk and censor counts (supplement Figure S5) from the full trial counts (main Figure 3A). The resulting local group has 27 people assigned to sac-TMT and 21 to control. Within each arm at each landmark, the death count is initial size minus at-risk count minus cumulative censor count.

| Landmark | Sac-TMT: died / censored / at risk | Control: died / censored / at risk |
| --- | ---: | ---: |
| 6 months | 10 / 0 / 17 | 6 / 0 / 15 |
| 10 months | 17 / 0 / 10 | 11 / 0 / 10 |
| 12 months | 23 / 2 / 2 | 11 / 2 / 8 |
| End of plotted follow-up | 24 / 3 / 0 | 13 / 8 / 0 |

The 37 reconstructed deaths at the end of follow-up match the published local subgroup total. At the 12-month table landmark, even assigning both censored sac-TMT participants alive and both censored controls dead leaves **23.28 percentage points more deaths in the sac-TMT arm**. The opposite assignment yields a 40.21-point gap. These are logical bounds on this trial's empirical 12-month contrast, not confidence limits or a causal claim. As a cross-check, using the risk sets and all possible orders of deaths and censoring between months 10 and 12 gives a local Kaplan–Meier survival estimate in 9.26–14.81% for sac-TMT versus 47.62% for control, using the table's landmark convention.

Comparing the **disjoint** local histology groups gives a ratio of overall-survival hazard ratios of **3.78** (approximate 95% CI 1.76–8.13, nominal p=.00065); the progression-free survival contrast is 2.76 (1.42–5.39, p=.0029). These are new approximate summary contrasts, not participant-level interaction fits. They use log-scale standard errors recovered from the printed intervals, assume independent subgroup estimates, and are not multiplicity-adjusted. They describe the recorded local labels, not a validated biological effect modifier.

## Why the central classification cannot be inferred

Supplement Table S4 lists **48** locally classified cases and **28** centrally classified cases, with **23** in both. The public appendix does not give survival by arm for the central group or the joint table of survival, arm and both labels. The difference is not just theoretical. Assign the 23 overlapping cases as 12 sac-TMT and 11 control, then the five central-only cases as two sac-TMT and three control. Give the central-only cases one death in each arm by month 12. Both of these completions fit the published margins, even leaving both pairs of censored patients alive:

| Hypothetical allocation | Sac-TMT deaths among the 14 central cases | Control deaths among the 14 central cases |
| --- | ---: | ---: |
| Eight sac-TMT and seven control deaths in the overlap | 9 | 8 |
| Eight sac-TMT and nine control deaths in the overlap | 9 | 10 |

These are feasibility witnesses, not imputed patient records. The margin data therefore permit either direction in the central subset despite the strong local signal. Table S6 also places 31 of the 48 local cases in the TROP2-low group. The reported OS HR for TROP2-low changes from 1.07 (0.72–1.60) to 0.89 (0.56–1.41) after excluding local carcinosarcoma (Figure 3B and Table S16). The full-sample low-versus-medium/high ratio is 1.84 (approx. 1.15–2.95); the public figures do not identify a comparable interaction within centrally classified or locally noncarcinosarcoma disease.

Later antibody-drug conjugates were recorded in six of 21 local carcinosarcoma controls versus two of 27 sac-TMT participants (Table S13). If subsequent therapy could only prevent deaths by month 12, and removing it did not change outcomes of patients who did not receive it, it would take **at least five additional control deaths** to erase even the smallest local 12-month gap. This is a tipping-point illustration, not an estimate of the actual effect of later therapy. The six recipients are counted over all follow-up; the figures do not show which received therapy before 12 months or whose outcomes could have changed.

## Replay and sources

Run `python check.py` (standard library only). See [reference output](reference.txt). The primary inputs are the trial's [PFS figure](https://ars.els-cdn.com/content/image/1-s2.0-S0140673626020994-gr2.jpg), [OS figure](https://ars.els-cdn.com/content/image/1-s2.0-S0140673626020994-gr3.jpg) and [public supplemental appendix](https://ars.els-cdn.com/content/image/1-s2.0-S0140673626020994-mmc1.pdf) (Figures S5 and Tables S4, S6, S13 and S16; print pages 14, 27, 29, 36 and 39). Source-file hashes appear in `sources.sha256`. No individual records were used. This independent aggregate check does not change the main trial result, provide treatment guidance or establish benefit or harm in the centrally diagnosed subgroup.
