# Could missing heart voltage maps explain the apparent difference in ablation outcomes?

**Not in the observed COAST-AF recurrence counts.** All possible assignments of the 11 missing maps leave fewer documented recurrences with the added procedure in patients with low-voltage areas, but not in patients without detected areas. Independently, the IDEAL-AF advantage was already present in the more restrictive one-procedure, drug-free outcome; counting successful repeat procedures barely changed the observed gap. These are aggregate-data robustness checks, not clinical recommendations.

## COAST-AF: complete the maps without changing observed outcomes

The [COAST-AF publication](https://doi.org/10.1001/jama.2026.24331) reports 124/251 and 146/254 recurrences overall for the strategy with additional low-voltage ablation when indicated and the control strategy (pulmonary vein isolation alone). It reports the following in the mapped subgroups:

| Map result | Additional-ablation strategy | Control |
|---|---:|---:|
| Low-voltage area detected | 68/138 | 90/130 |
| No low-voltage area detected | 56/113 | 51/113 |

The 11 missing maps are all in the control arm. Subtraction from the published total shows that five of these participants had a documented recurrence and six did not. Assigning any number of each category to the low-voltage subgroup gives 42 distinct count tables. The observed treatment-minus-control risk differences across all tables are:

| Crude recurrence contrast | Range across all map assignments |
|---|---:|
| Low voltage detected | −21.10 to −16.90 percentage points |
| No low voltage detected | +2.10 to +6.70 points |
| Difference between those two differences | −27.80 to −19.00 points |

A separate worst-case exercise adds the two intervention and one control participants excluded from the modified intention-to-treat sample, assigning both map and outcome freely. The corresponding ranges are −22.02 to −15.69, +0.80 to +7.93, and −29.03 to −17.66 points. Those labels and outcomes are hypothetical, not assertions about excluded patients.

### Stress test for errors among the *recorded* maps

Keeping documented recurrences fixed, and assigning the 11 missing labels freely, a minimum of **21 recorded labels** would have to change to erase or reverse the crude difference in risk differences. This is an adversarial threshold, not an estimate of mapping error. For example, assign all six missing nonrecurrences and none of the five missing recurrences to the control low-voltage group, and also move 21 recorded control nonrecurrences into that group. The crude interaction then shifts to +0.12 points. For the proof of minimality, each arm's contribution is the risk gradient between its two map groups. Enumerate all possible low-voltage event and nonevent counts, with the minimum edits being the sum of distances to the ranges allowed by the original table and the missing labels. Combine the two arms' best opposing gradients at each edit budget. No budget of 20 or fewer reaches zero.

These are bounds on **documented event proportions over reported follow-up**, not a refit of the time-to-event analyses or confidence intervals for a population interaction. In the no-LVA group the strategy generally did not add the targeted lesions; the positive observed contrast is not evidence that those lesions are harmful in that group. The analysis does not correct for variable follow-up, voltage measurement differences, chance subgroup imbalance, or other sources of bias.

## IDEAL-AF: the gap was already present after one procedure

In the distinct [IDEAL-AF trial](https://doi.org/10.1001/jama.2026.17274), only patients with sufficiently large low-voltage areas were randomized. Table 2 reports 64/102 vs 34/107 drug-free, arrhythmia-free successes after one procedure (**+30.97 points**) and 69/102 vs 40/107 under the primary definition allowing up to two (**+30.26 points**). The broader definition adds five and six successes respectively. Even converting the five omitted primary outcomes in each arm to successes independently where most unfavorable gives a positive range of **+25.59 to +35.17** points.

Ten versus eight participants had a reported serious adverse event. Without knowing which also had one-procedure drug-free rhythm success, the exact observed advantage for the joint outcome “one-procedure drug-free rhythm success and no reported serious adverse event” is **+21.17 to +38.45 points**. The lower endpoint counts every serious event as overlapping success in the added-ablation group and none in control; the upper takes the reverse. This is not a prespecified net-benefit endpoint or proof of equivalent safety. The trials used different eligibility and follow-up definitions, so these checks do not pool the two effect sizes.

Run the Python script from this directory to reproduce the calculations using only the standard library and the cited published aggregates.
