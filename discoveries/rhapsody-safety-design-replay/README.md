# The RHAPSODY safety-design probabilities do not reproduce

**Reproducibility note, not externally peer reviewed.** The published trial's treated-group toxicity counts and confidence limits reproduce. The public protocol's planned operating characteristics do not all follow from its printed event-count rules. The distinction affects what a reader can infer about the design and sensitivity to one additional event, not whether the reported treated groups met their toxicity screen.

## Replaying the planned design

The April 24, 2026 [protocol and statistical plan](https://cdn.clinicaltrials.gov/large-docs/46/NCT04190446/Prot_SAP_000.pdf), §§16.3.1–16.3.4, lists 52 and 26 evaluable patients, respectively. The rule to favor further study allows at most four severe late events for the 15-fraction arm and at most one for the 25-fraction arm. The same paragraph also says 51 rather than 52 for the favorable decision in the shorter-course arm. We evaluate both readings without assuming which was implemented.

For any true probability p the printed fixed-count rule favors further study with probability P[Binomial(n,p) ≤ k]:

| Arm and rule | True 20% | True 15% | True 10% | Target toxicity |
|---|---:|---:|---:|---:|
| 15 fractions, protocol table | 0.5% | 10% | 46% | 89% at 5% |
| 15 fractions, ≤4 of 52 | 1.37% | 9.31% | 39.54% | 88.26% at 5% |
| 15 fractions, ≤4 of 51 | 1.59% | 10.22% | 41.31% | 88.96% at 5% |
| 25 fractions, protocol table | 0.2% | 10% | 57% | 93% at 2% |
| 25 fractions, ≤1 of 26 | 2.27% | 8.17% | 25.13% | 90.52% at 2% |

The shorter-course nominal power can be rounded to 89% on the 51-patient reading, but that does not reconcile the rest of the table. In particular, the 25-fraction rule declares a promising result about 25% of the time at true 10% toxicity, not 57%. These are exact operating probabilities for the stated fixed thresholds, not a post hoc power calculation using observed event rates.

The [journal report](https://doi.org/10.1001/jamanetworkopen.2026.47345) describes a two-sided 10% design and reports central exact 90% intervals. Requiring the upper endpoint of such an interval to be below 15% is a **5% lower-tail test**, not a 10% lower-tail test. At the planned sizes, that stricter criterion permits at most three and zero events; it has 73.83% and 59.14% power at the stated 5% and 2% target rates. This is an alternative confidence-bound criterion, not a claim that it was the registered stopping rule.

## What does and does not change in the trial

The treated-group counts (3/53 and 0/28) meet either interpretation at the aggregate level. The central exact 90% upper bounds are 13.98% and 10.15%, matching the paper to rounding. Even if the protocol rule is applied to only the first specified patients, the totals place both groups below its event limits, independently of ordering. Adding one event to either treated group, holding the denominators fixed, puts that group's upper bound above 15% (16.44% or 15.85%). The [registry](https://clinicaltrials.gov/study/NCT04190446) records the same treated-group estimates and describes the late-onset clock from radiation **start**; protocol §16.4.1.1 uses **completion**, as do the decision-rule paragraphs. Public aggregate results cannot tell whether reclassifying the window would move an event.

Neither an absolute toxicity screen nor a nonsignificant comparative test establishes that the shorter schedule preserves disease control. The exploratory four-year disease-free survival estimates differ by −5.5 percentage points (15 minus 25 fractions); an approximate independent-arm contrast inferred from the published log-scale intervals spans −30.5 to +19.5 points. It is not a replacement for a patient-level survival analysis or a noninferiority test. [PEACE V–STORM](https://pubmed.ncbi.nlm.nih.gov/40339593/) compares a different pair of treatment strategies, not these two fractionation schedules, so it cannot close this gap.

## Verification

Run `python3 replay.py`; [reference output](replay-output.txt) is included. The same values are calculated by an exact rational binomial sum and an independent convolution of Bernoulli probability masses. Only public aggregate counts and decision rules are used. The original protocol and paper are linked, not redistributed. AI-assisted analysis and code. No treatment recommendation is made.
