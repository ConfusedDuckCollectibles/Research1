# Seven events behind the younger MINDACT UltraLow comparison

In the [SABCS 2026 MINDACT UltraLow analysis, RF8-1](https://sabcs.org/events/2026/rapid-fire-8/#panel-7f8f99e7), participants aged 50 or younger had nearly identical eight-year distant metastasis-free interval estimates: 91.3% without chemotherapy and 91.4% with it. **The published numbers imply just three events without chemotherapy and four with it by year eight**, assuming the stated Kaplan–Meier estimator and ordinary rounding. This is an exact constraint on the observed events, not an estimate of the causal effect or evidence that the treatments are equivalent.

| Outcome among participants aged ≤50 | No chemotherapy | Chemotherapy |
|---|---:|---:|
| Distant metastasis-free interval events through year 5 | 2 | 3 |
| Additional events after year 5 through year 8 | 1 | 1 |
| Events through year 8 | 3 | 4 |
| Deaths counted in breast cancer-specific survival through year 8 | 1 | 1 |

The death counts are a separate endpoint and are **not** added to the distant metastasis-free interval counts. The underlying event times, censoring pattern, and exact age-by-treatment sample sizes are not identified.

## Why the counts are forced

The abstract reports 88 participants aged 50 or younger. If a Kaplan–Meier curve starts with at most n participants and has e failures, then its survival at that time is at most 1−e/n: without any prior censoring, the product telescopes to that value, and prior censoring only makes each event's drop larger. At tied events the product can be written as successive single events.

- **No chemotherapy.** A single event giving the reported five-year 94.4% requires 18 at risk. Any subsequent event would have at most 17 at risk and would push the estimate below 90%, incompatible with the reported eight-year 91.3%. Thus there were at least two events by year five, requiring at least 36 participants.
- **Chemotherapy.** To move from 93.6% at five years to 91.4% at eight years, the first event in that interval must have at least 41 at risk, even allowing rounding. Any earlier events therefore had larger risk sets. One or two earlier events could not have lowered the curve to 93.6%; at least three were needed, requiring at least 47 participants.
- The combined limit of 88 leaves at most 41 in the no-chemotherapy group and 52 in the chemotherapy group. Their published eight-year estimates then allow at most three and four events respectively. Since each estimate decreased after five years, both groups hit those upper limits. The same bounds force one event per arm for the reported eight-year breast cancer-specific survival estimates of 97.0% and 97.9%.

The Python check enumerates exact fractions for all feasible integer risk-set sequences in these bounds. The separate JavaScript check walks the event sequence recursively with integer cross-products. Both allow either boundary of every rounding bin, so the counts do not rely on a convention for half-way rounding. Neither implementation uses the printed confidence intervals or log-rank p-values.

## Cross-check using the pooled and older curves

If the all-age row is the ordinary pooled Kaplan–Meier estimate for these same participants (not age-standardized), the same arithmetic fixes the all-age observed count: **five events without chemotherapy and six with it by year eight**. Among older participants, chemotherapy had one event by year five and two by year eight. The older no-chemotherapy curve has the same printed 97.4% at years five and eight, so there was no intervening event (one event would move the curve by more than rounding can conceal).

Only the younger event can therefore drive the pooled no-chemotherapy drop from 96.4% to 95.4%. Even the most favorable rounded values require at least 88 people still at risk at that event: 87 gives at most .9645 × 86/87, below .9535. At most 39 can be younger (41 at entry minus two earlier events), so at least 49 must be older. A single older event before year five would produce 97.4% only with 38 or 39 at risk and could leave at most 38 later. Thus the older group had two events, its maximum from the reported percentage and group size.

## What the report does and does not establish

This randomized trial subset has a favorable prognosis in both groups. But the seven events and wide per-arm confidence intervals (81.9%–100% and 83.4%–100% at eight years) are not an equivalence test. The table reports almost no difference in the observed estimates, not a precise estimate that rules out a clinically relevant benefit or harm.

The [2021 MINDACT age analysis](https://pubmed.ncbi.nlm.nih.gov/33721561/) reported a five-point eight-year estimate in a broader genomically low-risk group, with a confidence interval that crossed zero. It used **distant metastasis-free survival**, not the **distant metastasis-free interval** endpoint used here. The cohorts overlap and the endpoints differ, so the two point estimates cannot establish an interaction with UltraLow status or be treated as independent replications.

## Reproduce

Run `python counts.py` and `node independent.mjs`. Inputs are the rounded aggregate estimates and reported subgroup and arm totals; the source abstract is linked, not redistributed. This secondary analysis used no individual records. It is not peer reviewed and is not a treatment recommendation.
