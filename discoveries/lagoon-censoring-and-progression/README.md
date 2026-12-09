# LAGOON: what differential censoring can and cannot explain

**The monotherapy arm’s disadvantage on investigator-assessed progression or death at 6 and 9 months survives every assignment of outcomes after censoring. The combination’s apparent progression-free survival advantage does not pass this same assumption-free sensitivity check.** The combination did have more estimated time without recorded progression under both assessments, but the mean survival-time difference was smaller.

This is an independent aggregate reanalysis, not clinical advice. [Besse et al., LAGOON](https://doi.org/10.1016/j.jtho.2026.106248) randomized 724 people with relapsed small-cell lung cancer: 240 to lurbinectedin alone (A), 242 to lurbinectedin plus irinotecan (B), and 242 to investigator-selected chemotherapy (C). Neither experimental arm showed a statistically significant improvement in overall survival, the primary outcome. The analysis uses the paper's denominators, [Figure 2](https://ars.els-cdn.com/content/image/1-s2.0-S1556086426027012-gr2_lrg.jpg), and [Supplementary Figures 1–2 and Tables 4–5](https://ars.els-cdn.com/content/image/1-s2.0-S1556086426027012-mmc1.pdf). The paper and [trial registry](https://clinicaltrials.gov/study/NCT05153239) list different enrollment totals; source reconciliation is not necessary for the within-figure calculations here.

## 1. Exact result from counts only

At month 6 the investigator-assessed progression-free survival (PFS) risk table shows **41 of 240** still at risk on monotherapy and **64 of 242** in the control group. Only **17** monotherapy participants were censored at any point in that PFS analysis. Even counting all 17, including people censored later, as if they could have been event-free but unobserved at month 6 gives at most 58/240, below 64/242. At month 9 the equivalent bound is 34/240 against at least 37/242.

| Landmark | Monotherapy minus control in the randomized sample, allowing every missing-outcome assignment |
| --- | ---: |
| 6 months | −28.37 to **−2.28 percentage points** |
| 9 months | −27.21 to **−1.12 percentage points** |

These are bounds under the risk table's time-point convention, not confidence intervals. They do not assume the censoring mechanism is benign, but they take recorded progression and risk-table counts as given. They do not address assessment bias, other missingness mechanisms, sampling uncertainty, or whether overall survival was worse. The blinded independent-review PFS chart by itself does not yield the same sign-definite bound.

## 2. Check how many participants could already have been censored

The paper provides overall censor totals, not counts at each landmark. We also use the relationship between the height of a Kaplan–Meier (KM) step curve and the changing risk set. Between two landmarks, let $R_i$ and $R_j$ be the risk counts, and let $c$ people have been censored in that interval. The survival-curve ratio lies between $R_j/(R_i-c)$ (all censoring before events) and $(R_j+c)/R_i$ (all events before censoring), when the end risk count is positive. When it is zero, we treat the lower bound as vacuous. Small enumerated risk sets independently verify the two extreme orders. Reading each curve with three pixel settings and expanding each landmark by ±0.07 months and ±0.006 in survival probability, we derive integer bounds on each difference in cumulative censor counts, then combine all landmark pairs by exact shortest paths. The expanded sensitivity uses ±0.13 months and ±0.012 in probability. Both are sensitivity envelopes for reading and timing, not formal uncertainty bands or estimates of patient outcomes.

For example, at month 6 the expanded settings allow **20–54** early censors for the combination, versus **44–67** for control by independent review. There were **81 versus 59** still at risk. Erasing the raw at-risk difference would require at least 22 more unobserved progression-free outcomes in the control arm than in the combination arm. Those outcome assignments are not ruled out by the aggregate data. Under the most permissive assignment, the calculated six-month PFS gap spans **−18.60 to +31.40 points**. It is not a confidence interval and does not show that such assignments occurred. It shows why the direction of the combination's six-month PFS effect cannot be certified from the published margins alone without assumptions about what happened after censoring.

## 3. Where the estimated time gains sit

Separate integration of the published OS and PFS curves gives these experimental-minus-control restricted mean differences, in months. The figure shows the same control curve twice for each endpoint; we average the two digitizations.

| Arm | Horizon | Time alive | Time alive before progression, independent review | Time alive before progression, investigator |
| --- | ---: | ---: | ---: | ---: |
| Monotherapy | 12 months | −0.53 | −1.16 | −1.04 |
| Monotherapy | 18 months | −0.91 | −1.27 | −1.18 |
| Combination | 12 months | +0.33 | +0.80 | +0.69 |
| Combination | 18 months | +0.37 | +1.15 | +0.78 |

The independent-review estimate of the combination's extra time alive before progression was about 0.37 months larger than the investigator estimate at 18 months. Subtracting each PFS area from the OS area yields about **0.78 or 0.41 fewer estimated months after recorded progression** in the combination arm, depending on the assessment. This difference is averaged across everyone randomized, not among people who progressed. It does **not** show that the combination shortened anyone's life after progression, establish a causal mechanism, or correct differential censoring. Digitization checks reproduce the labeled medians within 0.13 months and leave the area comparisons essentially unchanged. No patient-level sampling uncertainty is available for these contrasts.

The supplement's weighted, hypothetical analysis without subsequent therapy omitted 25 combination-arm and 33 control-arm participants with missing baseline covariates. Among those included, subsequent therapy was initiated in 118/217 vs 115/209, a gap of −0.65 percentage point. Assigning the known omissions either initiation status gives a range of −12.40 to +11.57 points in the full randomized sample. Those totals alone cannot establish that controls received more subsequent therapy; timing and drugs might differ. The supplement's marginal hypothetical HR of 0.77 (95% CI 0.51–1.17) is model-dependent and does not identify why the OS result was inconclusive.

## Replay

Run `python -B replay.py` using Python 3, NumPy ≥2, Pillow plus cURL and Poppler's `pdfimages`. The script fetches two publisher artifacts and checks their SHA-256 hashes before use; none is republished here. Pass a directory argument to reuse a local cache. At-risk counts and total censor counts in [bounds.py](bounds.py) were manually transcribed from the original figures. Checking that transcription is part of independent verification. [Results](results.txt) include both pixel envelopes, exact bounds and model-free missing-outcome checks.
