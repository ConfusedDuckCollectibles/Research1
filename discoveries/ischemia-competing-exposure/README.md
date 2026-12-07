# Does survivor exposure explain the mortality split in ISCHEMIA-EXTEND?

People who avoid a cardiovascular death stay alive and can later die of something else. In the final follow-up of the ISCHEMIA trial, could that arithmetic alone explain the higher point estimate for noncardiovascular mortality with an initial invasive strategy? **Not for the published point curves.** Even if events are adversarially rearranged inside the reported follow-up intervals, equal noncardiovascular hazards can explain at most **0.314 percentage points** of the **1.01-point** difference. We also find that the direction of the crude noncardiovascular death-count comparison is substantially more sensitive to uncertain causes than the cardiovascular direction.

This is an aggregate-data sensitivity analysis of [Hochman et al., JAMA, 2026](https://doi.org/10.1001/jama.2026.20375), using Supplement 3, eTables 1, 2 and 9. The investigators already used the timing of curve separation to question a simple competing-risk explanation. Here we supply an explicit bound, independent of within-interval timing, and examine arm-specific cause recoding. The long-term trial did not establish a survival benefit or a statistically significant excess of noncardiovascular deaths at 11 years. **Neither does this calculation.**

## 1. Same cause-specific hazard, more time alive

Let S be the fraction still alive and F the cumulative incidence of one cause. Its increment is dF = S dH, where H is that cause's cumulative hazard. If the two arms had exactly the same population-level hazard for the selected cause, the invasive incidence increments would be the conservative increments weighted by the ratio of their respective survivals. This is a condition on **the reported marginal curves**, not equality of individual risks. Randomization does not make the populations who survive to a later date interchangeable.

Within each interval, the ratio is at most invasive survival at its left end divided by conservative survival at its right end. Swapping the endpoints gives the lower bound. We use 1 minus the sum of the two published cause-specific cumulative incidences for each arm, **not** the separate all-cause Kaplan–Meier curve: the cause analyses handled 40 otherwise recorded deaths differently. We multiply the interval ratio bounds minus 1 by the conservative cause-incidence increment and sum. The calculation rounds each input outward by half its last reported digit, using conservative endpoints and exact fractions.

| 11-year contrast, invasive minus conservative | Observed point difference | Possible exposure-only difference for the published rounded point curves |
|---|---:|---:|
| Noncardiovascular mortality | +1.01 pp | −0.175 to +0.314 pp |
| Cardiovascular mortality | −1.35 pp | −0.354 to +0.591 pp |

A simpler independent check uses the single largest possible survival ratio across all intervals, 1.05120. Even without knowing which year the noncardiovascular events occurred, this ratio applied to the entire 8.09% conservative incidence gives an upper exposure-only difference of 0.415 percentage points, still below 1.01. The interval-weighted calculation is tighter. At six years it allows at most +0.082 pp, versus the reported +1.58 pp point difference. Both calculations allow arbitrary timing within each reported interval. See [code](exposure_bound.py) and [output](exposure.txt).

These are **not confidence bounds**. The trial's 95% interval for the 11-year noncardiovascular difference crossed zero. Sampling variability, cause adjudication and changes in the mix of survivors are all still possible explanations. This exercise isolates only the population-level explanation “equal instantaneous noncardiovascular hazards and different survivor exposure.”

## 2. What if unknown causes differ between arms?

These counts cover the full period of available follow-up and are a different estimand from the 11-year cumulative incidence. Combining the two published cause-classification schemes identifies 263 invasive and 311 conservative deaths recorded as cardiovascular under either coding; 193 and 166 as noncardiovascular under either coding; and 62 versus 76 ambiguous deaths. The last totals comprise two groups: 45 versus 53 reported unknown causes that were reclassified in the published sensitivity analysis, plus 17 versus 23 with causes inaccessible. We fix the reported classified counts, use all randomized participants as denominators, and vary only these ambiguous labels.

- Without assumptions about those labels, the sharp crude observed-count difference can be −4.774 to +0.555 pp for cardiovascular deaths, or −1.883 to +3.446 pp for noncardiovascular deaths. These are tied by the fixed all-death count; they are not independent uncertainty intervals.
- A common classification fraction in both arms, allowed to differ between the two types of ambiguity, cannot reverse either point direction in the crude observed counts.
- Allowing arm-specific fractions, the minimum difference in the cardiovascular attribution fractions needed to reverse the observed-count direction is **77.78 percentage points** for cardiovascular deaths and **23.53 points** for noncardiovascular deaths, using integer assignments. The threshold is on the **larger** of the two between-arm attribution gaps, one for each ambiguity type. Under continuous probabilities instead of integer assignments the thresholds are 76.84 and 21.42 points. These are tipping scenarios, not estimates of actual misclassification.

This shows why same-rule recoding is a much narrower sensitivity analysis than allowing different attribution across the two arms. It does **not** show that the trial miscoded any death or identify how recoding would change its adjusted hazards. See [enumeration](counts.py) and [outputs](counts.txt).

## Replay and limitations

Run `python exposure_bound.py` and `python counts.py` with Python 3. No individual records, third-party code, or supplements are redistributed. The public numerical inputs are documented in the code. The analysis does not correct censoring, identify causal mechanisms, provide treatment guidance, or overturn the primary all-cause finding. Independent AI-assisted analysis, not externally peer reviewed.
