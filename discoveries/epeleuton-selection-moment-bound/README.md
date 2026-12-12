# How much could enrollment alone explain in the epeleuton sickle-cell study?

**Result:** Selecting people with 2–15 crises in the previous year can explain a substantial fall in the average rate even with no treatment effect. But under a stable Poisson model with arbitrary differences between patients, matching the study’s reported baseline mean and spread puts the expected follow-up rate at **no lower than about 2.58 medically attended crises per person-year**. The observed follow-up estimate was 1.95. The bound allows a much bigger drop than a model that assumes all patients have the same underlying rate. It does **not** establish that the remaining gap was caused by epeleuton.

## What the study reported

The [phase 2 ASH abstract, No. 331](https://onlineprogram.hematology.org/paper-details.aspx?pid=686247) reports a baseline mean of 3.97 and standard deviation of 3.60 for the annualized rate of crises leading to a healthcare visit. It reports a follow-up mean of 1.95. The [National Cancer Institute trial listing](https://www.cancer.gov/research/participate/clinical-trials-search/v?id=NCI-2023-10641) confirms the screening range of 2–15 crises in the prior year. The study was open-label and had no randomized control. The [ASH press release](https://www.hematology.org/News-and-Media/Press-Releases/2026/Epeleuton-Reduces-Painful-Episodes-in-People-Living-With-Sickle-Cell-Disease) describes 29 participants with primary-endpoint assessments out of 31 in the main cohort. The abstract does not spell out the sample denominator for each reported variance, so the replay gives both conventions.

## An exact bound for one no-effect benchmark

Give each patient a stable annual crisis rate λ. Counts in disjoint windows are independent Poisson draws conditional on that rate. Rates can vary arbitrarily across patients, including across any baseline biomarker categories. An individual can also have any stable probability q that a crisis counts as medically attended. Under the model, crises are independently marked at that probability, so the calculation allows the eligibility count and the medically attended outcome to differ. It does not assume that enrollment or follow-up ascertainment in the actual trial behaved this way.

For a patient with rate λ, let U and V be the first and second moments of the prior-year **total** count after conditioning on 2–15. An exact polynomial certificate establishes

```
λ ≥ -2.864 + 1.455 U − 0.0117 V    for every λ > 0 .
```

Multiply the inequality by the positive truncated Poisson normalizer (the sum of λ^k/k! for k from 2 through 15) and divide by λ². The resulting polynomial is positive at zero and has no positive real roots. The proof uses exact rational Sturm sequences, with an optional independent SymPy check. It is not a bound on a rate grid.

With independent marking, the baseline healthcare count has moments qU and q²(V−U)+qU. Replacing λ on the left with qλ and U and V on the right with these marked moments still gives a valid inequality: the additional nonnegative term relative to q times the original inequality is (1−q)[2.864−0.0117 q(V−U)], since V−U is at most 15×14. The inequality therefore survives mixing across any rates λ and marking probabilities q.

Plugging in the reported mean and the corresponding second moment gives **2.5815** with an assumed sample denominator of 29, or **2.5812** with 31. Allowing the reported mean and SD to be rounded to two decimals gives a conservative bound of **2.574**. A constructed three-rate mixture with no effect matches both baseline moments and yields **2.5824**, within 0.001 of the nominal bound. This artificial mixture is only a proof of near-attainability within the benchmark, not an estimate of patient types.

## Interpretation

After calibrating to the reported baseline moments, this benchmark can account for about 1.39 of the observed 2.02-event drop in annualized means through selection alone. The comparison treats sample summaries as if they were known population moments. It is **not a hypothesis test**, confidence interval, indirect drug effect estimate, or proof that selection and noise cannot explain the observation. A short follow-up, sampling variability, changes in background care or documentation, recent flare dynamics that violate a stable Poisson rate, time-varying healthcare attendance and missing outcomes are all outside the bound. A randomized concurrent comparison is needed to estimate the effect on clinical events.

Replay: `python bound.py` with Python 3 standard library; optional SymPy independently checks the polynomial. Only public aggregate statistics are used. Independent AI-assisted analysis, not externally peer reviewed and not treatment advice.
