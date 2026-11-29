# What the pooled stroke rates after AF ablation measure

**Two audit findings.** A 2026 review's nine pooled incidence rows can be reproduced almost exactly by treating the already annualized study rates as fractional counts and using one equal unit of exposure per study. This reconstruction does not use the reported event counts or follow-up. Separately, all four events in the review's higher-risk group labeled as receiving no antithrombotic therapy came from the trial arm assigned aspirin. The pooled number is not an estimate from a cohort uniformly assigned to no antithrombotic therapy.

## Sources and separation of questions

This note audits the **absolute pooled incidences** in Figures 3–4 and S4 of [Rodriguez-Riascos et al., 2026](https://doi.org/10.1161/CIRCEP.125.014692), using their supplementary Tables S5–S6 ([open full text and supplement](https://pmc.ncbi.nlm.nih.gov/articles/PMC13098661/)). It does not recalculate their treatment-effect network or establish the comparative safety of stopping medication. The three randomized trials used distinct protocols: [OCEAN](https://doi.org/10.1056/NEJMoa2509688) randomized rivaroxaban versus aspirin; [ALONE-AF](https://doi.org/10.1001/jama.2025.14679) and [ODIn-AF](https://doi.org/10.1007/s00392-023-02319-9) randomized continuing oral anticoagulation versus a strategy without mandatory replacement antithrombotic therapy. The review's Methods and limitations acknowledge that difference. Actual patient exposure can differ from assignment; no patient records were used here.

## 1. How the incidence rows can be reproduced

For each row let `r[i]` be the published rate per 100 person-years in Tables S5–S6, let `S = sum(r[i])`, and let `k` be the number of studies. Use the point estimate `m = S/k` and the log-scale Wald interval `m × exp(±1.959964/sqrt(S))`. These equations are the equal-exposure intercept-only Poisson score and information calculation when the numeric rates are treated as fractional event counts. The independent Python and JavaScript calculations reproduce eight complete reported rows to display rounding; the last differs by 0.02 only at its upper endpoint. This identifies a reproducible numerical pattern, not access to the authors' analysis code. An arithmetically equivalent workflow could produce it.

| Absolute incidence row | Published rate (95% CI) | Equal-exposure fractional-input replay |
|---|---:|---:|
| Continued anticoagulation, stroke | 0.27 (0.04–1.78) | 0.27 (0.04–1.78) |
| Continued anticoagulation, TIA | 0.13 (0.01–1.98) | 0.13 (0.01–1.98) |
| Continued anticoagulation, major bleeding | 0.74 (0.24–2.31) | 0.74 (0.24–2.31) |
| Continued anticoagulation, relevant nonmajor bleeding | 2.80 (1.56–5.03) | 2.80 (1.56–5.03) |
| Mixed comparator, stroke | 0.23 (0.02–2.43) | 0.23 (0.02–2.43) |
| Mixed comparator, TIA | 0.17 (0.01–2.66) | 0.17 (0.01–2.66) |
| Mixed comparator, major bleeding | 0.09 (0.00–3.77) | 0.09 (0.00–3.79) |
| Mixed comparator, relevant nonmajor bleeding | 0.72 (0.19–2.73) | 0.72 (0.19–2.73) |
| Higher-risk mixed comparator, stroke | 0.22 (0.02–2.46) | 0.22 (0.02–2.46) |

All rates are per 100 person-years. This match includes both interval endpoints, not just the arithmetic mean. In contrast, an ordinary common-rate Poisson likelihood uses real event counts as responses and includes actual exposure as an offset. Using the review's counts and *nominal* person-time gives 4/912 × 100 = **0.439** for higher-risk stroke, with a central exact Poisson interval **0.120–1.123**. This is a reference calculation to illustrate the scale, not a replacement clinical or random-effects estimate. It assumes a common constant rate and combines unlike treatment assignments. Writing the same input rates per 1,000 instead of per 100 would also change the fractional-count interval's relative width, although the underlying observations are unchanged.

## 2. Who was in the comparator, and where the strokes occurred

The full pooled comparator included **643/1,161** participants assigned aspirin in OCEAN, who supplied **1,929/2,864** nominal person-years and **7/8** counted strokes in Table S5. In the higher-risk subgroup (CHA₂DS₂-VASc ≥3), the corresponding shares are **204/379**, **612/912**, and **4/4**, from OCEAN Table 1 and review Table S6. The remaining 300 nominal person-years had no counted strokes. Even granting all 300 as observed time, a simple constant-rate Poisson model for zero events has a one-sided 95% upper bound of **1.00 per 100 person-years** (1.23 for the central two-sided interval). These are conditional illustrations, not evidence that anyone should change treatment. Actual event-free follow-up is not supplied by the nominal exposure totals.

## 3. Checking a rate copied from OCEAN

OCEAN Table 2 pairs seven aspirin-arm clinical strokes and zero systemic emboli with an annualized rate of 0.58 per 100 person-years. The review copies 0.58 into Table S5. If the rate uses seven first events divided by the same event-free exposure as [OCEAN Figure 2](https://hdl.handle.net/2268/338069), it would require 1,197–1,217 person-years after allowing rounding. But the figure reports 629, 615, 605, 592, 580 and 346 people at risk from months 6 through 36. Summing the six right endpoints times half a year gives **at least 1,683.5 person-years** on the ordinary monotone at-risk interpretation. The corresponding upper bound on the count-based rate is 0.416 per 100 person-years. Using only the first five intervals, omitting the 36-month tick entirely, still gives 1,510.5 person-years. The review's Table S5 footnote attributes differences to exact follow-up; ordinary differences between nominal and exact exposure on the plotted analysis do not bridge this gap. A different analysis population, recurrent-event numerator or rate estimand would need to be identified before calling the reported value an error. This check does not recalculate the trial's risk ratio, hypothesis test, or any safety result.

## Reproduce and interpret

Run `python3 replay.py` and `node check.mjs` (standard libraries only). Python evaluates the closed-form expression and inverts the Poisson count distribution for the reference intervals. JavaScript solves the fractional-count score by bisection and calculates its curvature, and separately verifies the person-time inequality using integers. The inputs are public aggregate values, not copies of the source PDFs. This AI-assisted audit has not been peer reviewed or confirmed by the original authors. It supports clarifying the inputs and treatment labels; it is not treatment advice, a claim of equivalence, or a new comparison of aspirin versus no treatment.
