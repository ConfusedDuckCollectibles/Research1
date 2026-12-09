# How much does the longer-episode signal depend on the outcome family?

**Finding.** In PIFPAF-PFA, the one-day arrhythmia recurrence signal survives a correction restricted to five duration thresholds under a log-Wald reconstruction. Including arrhythmia burden as a sixth related outcome puts it on the 0.05 boundary. The published margin of uncertainty does not establish that the effect is stronger for one-day than for 30-second recurrences.

Source: [Roten et al., PIFPAF-PFA, JAMA, DOI 10.1001/jama.2026.17598](https://pubmed.ncbi.nlm.nih.gov/42667231/), published online August 29, 2026 and in the December 8 issue; [registered outcomes, NCT05986526](https://clinicaltrials.gov/study/NCT05986526). This uses public aggregate rates and intervals, not monitor records.

## The duration question

The primary 30-second recurrence result was not statistically significant: 51 events in 102 assigned to posterior wall isolation in addition to pulmonary vein isolation, versus 63 in 104 assigned to pulmonary vein isolation alone (reported rate ratio 0.75, 95% CI 0.51–1.09, P=.13). The article reports 29 secondary endpoints and treats them as hypothesis-generating. The five longer thresholds are listed as secondary outcomes in the current registry.

We reconstruct two-sided normal-test P values assuming each published RR interval is symmetric on the log scale with a 1.96 critical value. Allowing each printed RR and CI endpoint to vary within its rounding cell gives an interval of compatible P values instead of a single implied number. This is not a recovery of the authors' exact model or an inference from rounded significance labels.

| Episode threshold | Compatible unadjusted P | Holm P across the five thresholds |
|---|---:|---:|
| 1 hour | .0425–.0475 | .1275–.1425 |
| 6 hours | .0624–.0678 | .1275–.1425 |
| 1 day | .0081–.0095 | **.0405–.0477** |
| 2 days | .0216–.0240 | .0865–.0961 |
| 7 days | .1329–.1365 | .1329–.1425 |

Including arrhythmia burden as a sixth related comparison gives the one-day result **.0486–.0572**; it is no longer unambiguously below .05. Burden itself was reported as P=.04 and is described as the key secondary efficacy endpoint in the registry. The two groupings are exploratory sensitivity checks, not a prespecified testing hierarchy or results for all 29 endpoints. Holm controls across either fixed family without assuming independence of the nested thresholds. The 29-test Bonferroni cutoff is .00172, below every P in these published duration intervals; this does not screen the unexamined endpoints.

## Different statistical significance does not establish a different effect

A one-day recurrence and a 30-second recurrence are measured on the same patients. Simply comparing their separate P values cannot establish that the added procedure works differently at those thresholds. Using the printed confidence interval widths, the approximate contrast of log rate ratios crosses nominal P=.05 only if the correlation of their estimated log rate ratios exceeds about **0.33**. At an assumed correlation of 0.25, P≈.060; at 0.50, P≈.029. The aggregate marginal estimates do not provide that covariance. This contrast is unadjusted and cannot be interpreted as a causal effect among a subgroup of patients with only long episodes.

The registry describes 120 seconds as the monitor's shortest programmable episode interval; the publication labels the analyzed primary endpoint as at least 30 seconds. The threshold wording alone does not establish that the reported analysis deviated from protocol: monitor detection and adjudication need not use the same minimum duration. As a separate crude sensitivity check, if a stricter endpoint excluded only some of the recorded events, the crude risks would tie after reclassifying 11 control-group participants with recurrence and none in the add-on group. That assumes those patients had no recurrence meeting the stricter criterion, not just that they had a shorter recorded episode. This does not recalculate the time-to-event analysis or say the reclassifications occurred.

## Replay

Run `python3 sensitivity.py` and `python3 verify.py`. Both use the Python standard library. The first computes extrema over a small rounding polygon and evaluates the alternative families and the covariance sensitivity. The second reparameterizes by the log point estimate and independently checks the extrema with a dense grid.
