# EXCALIBER-RRMM: more complete responses, not a higher recorded MRD-negative fraction among complete responders

**Result:** The 800-person EXCALIBER-RRMM update showed that more patients assigned iberdomide achieved complete response, and more achieved a complete response with no measurable residual disease (MRD). But **among the people who achieved complete response, about 88% were recorded as MRD-negative in both groups**. An exact descriptive decomposition puts 16.70 of the 16.75 percentage-point gain in the combined endpoint on the higher complete-response rate and 0.05 points on the recorded MRD-negative fraction among responders.

That is a difference in **what the aggregate numbers tell us**, not a reason to discount the trial's randomized benefits. It does not prove the two treatments have the same effect on the depth of response, and it does not explain the progression-free survival benefit.

## What is being counted

The [ASH December 12 update](https://www.hematology.org/News-and-Media/Press-Releases/2026/Iberdomide-Containing-Regimen-Doubles-Survival-in-Patients-with-MM) gives 400 patients per arm and 183 vs 107 complete responses. The [sponsor’s same-day report](https://news.bms.com/news/corporate-financial/2026/ZENBEXUS-iberdomide-in-Combination-with-Daratumumab-and-Dexamethasone-ZDd-More-than-Doubled-Progression-Free-Survival-in-Relapsed-and-Refractory-Multiple-Myeloma-in-Phase-3-EXCALIBER-RRMM-Trial/default.aspx) gives MRD-negative complete response at 40.3% vs 23.5%; one-decimal rounding with denominator 400 gives 161 vs 94. The [prior peer-reviewed report](https://pubmed.ncbi.nlm.nih.gov/42790445/) establishes that MRD testing was triggered by suspected complete response or better. We use the prior report for the endpoint definition, not as an additional independent cohort. The combined endpoint is documented MRD-negative **and** complete response. Its complement among the responders includes unreported or unevaluable assays, not just positive tests.

| Count or proportion | Iberdomide regimen | Control regimen |
| --- | ---: | ---: |
| Randomized in this comparison | 400 | 400 |
| Complete response | 183 (45.75%) | 107 (26.75%) |
| Recorded MRD-negative complete response | 161 (40.25%) | 94 (23.50%) |
| Recorded MRD-negative fraction among complete responders | 161/183 (87.98%) | 94/107 (87.85%) |

Let `p` be the complete-response fraction and `q` the recorded MRD-negative fraction among responders. The combined rate is `p*q`. Split the arm difference exactly as `(p1-p0)*(q1+q0)/2 + (q1-q0)*(p1+p0)/2`, which gives equal weight to the two orders of swapping the marginals. One component is 16.7037 percentage points and the other 0.0463 points. The observed conditional difference is 0.13 points; an illustrative, unadjusted Newcombe-Wilson interval is about −7.25 to +8.63 points. This describes selected groups, not a randomized equivalence comparison.

## Can it nevertheless deepen responses in comparable patients?

Complete response happens after randomization. The 183 and 107 responders may not have had the same underlying prognosis. To test what the margins alone can identify, define “always responders” as people who would reach complete response under either assignment ([principal stratification](https://doi.org/10.1111/j.0006-341X.2002.00021.x)). Even under the strong assumption that nobody who would respond on control would lose that response on the experimental regimen, the implied group has mass 107/400. There are 76/400 additional complete responders under treatment. The 161/400 treated MRD-negative complete responses can be assigned to those 76 or to the always responders in multiple ways. The always responders' treated MRD-negative rate can range from 85/107 to 107/107, versus 94/107 on control. That gives a difference between **−8.41 and +12.15 percentage points**.

These are sharp algebraic bounds at the observed margins treated as population rates, not confidence limits or estimated individual outcomes. If up to 2.5% of patients could lose a complete response under treatment, the range becomes **−19.59 to +13.40 points**; a 5% cap gives **−25.29 to +14.94 points**. The script checks each relation independently by enumerating feasible allocations. Even the narrowest range includes zero. No estimate of whether MRD mediates progression-free survival follows from this analysis: that requires longitudinal measurements, testing and censoring details, and separate assumptions. The randomized progression-free and combined MRD endpoint results stand.

Replay: `python check.py` with Python 3 standard library. This exploratory, AI-assisted analysis uses only the above public trial aggregates. Not externally peer reviewed, not treatment advice.
