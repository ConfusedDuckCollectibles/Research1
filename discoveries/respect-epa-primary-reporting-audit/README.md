# What RESPECT-EPA reported for its main outcome

**Reporting audit · December 1, 2026 · Not peer reviewed**

The RESPECT-EPA trial found fewer cardiovascular events in the EPA group, but its planned analysis did not meet the threshold for statistical significance. A 2026 review describes that same outcome as statistically significant and gives a different hazard ratio. The distinction matters: a promising result is weaker evidence than a confirmed primary result.

| Item | 2024 trial report | 2026 review abstract |
| --- | --- | --- |
| People with the primary outcome | 112 of 1,225 vs 155 of 1,235 | Same rounded percentages: 9.1% vs 12.6% |
| Primary time-to-event result | HR 0.79 (95% CI 0.62 to 1.00); stratified log-rank p=0.055 | HR 0.71; described as significant |
| What control participants received | Usual care, no placebo capsule | Methods say eligible studies were placebo-controlled; RESPECT-EPA and JELIS both included |

The [original RESPECT-EPA report, Figure 1A and Table 2](https://www.ahajournals.org/doi/pdf/10.1161/CIRCULATIONAHA.123.065520?download=true#page=7) reports a favorable but statistically inconclusive main result. It also reports a significant secondary outcome and a favorable additional post hoc analysis, which are distinct from the primary analysis. The [review abstract on PubMed](https://pubmed.ncbi.nlm.nih.gov/41870913/) and [publisher abstract](https://doi.org/10.2459/JCM.0000000000001857) give the other figure. The [original JELIS report](https://pubmed.ncbi.nlm.nih.gov/17398308/) describes its control as statin alone. Both trials were open-label with blinded endpoint assessment; neither randomized participants to a placebo capsule. This audit is limited to publicly verifiable abstract and trial statements; it does not infer what produced the review’s number.

## What can be reproduced from the counts?

The raw counts give an unadjusted risk ratio of **0.7285**, not a hazard ratio. Ignoring event timing and follow-up, the two-sided Fisher exact test gives **p=0.007778**. In that separate binary analysis, the [standard count-based fragility calculation](https://statmodeling.stat.columbia.edu/wp-content/uploads/2016/07/fragility-index-2014.pdf#page=3) reaches p≥0.05 when **11** EPA outcomes are changed from nonevent to event: p=0.047864 after 10 changes and p=0.055926 after 11. We could not reproduce the review’s **49** under this explicitly defined calculation. The binary check does not preserve the trial’s time-to-event method and does not establish fragility for its primary analysis.

Run `node replay.cjs` with Node.js. It verifies the exact hypergeometric numerator weights sum to the total for each tested table, then separately cross-checks every reported p-value by direct log-factorial calculation. See [expected.json](expected.json). Only published aggregate counts were used. No participants’ event times or nonpublic data were accessed. This audit does not change the trial results, resolve the placebo controversy in REDUCE-IT, or make a treatment recommendation.

Prepared with AI assistance for Research1.
