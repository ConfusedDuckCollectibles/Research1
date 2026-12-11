# Alzheimer's “warning onset” can collapse to a single baseline ranking

**Finding.** With the standard XGBoost accelerated-failure-time model and the study's year-specific percentile warning rule, an exact rank-based implementation can flag someone **in year one or never**, but cannot produce a genuinely new warning in a later year. This follows from the model and the rule, not from measured changes in anyone's health. The study's published warning-onset figure has exactly the pattern expected from a fixed baseline rank. This does not undo its bowel-disease associations or show that the underlying model has no prognostic value.

The scope is [the December 2026 npj Dementia study, equation (18) and Supplementary Fig. S5](https://doi.org/10.1038/s44400-026-00163-y). The paper treats the warning windows as exploratory model summaries, not dates of impairment or recommended times for an intervention. The calculation below makes the stronger structural limitation explicit.

## Why time does not change the flag

The study selects an XGBoost AFT model based on baseline predictors, then computes a predicted cumulative risk at each year from 1 to 20. Its warning rule compares each person's prediction with the 75th percentile of the development cohort's predictions **at that same year**. With the standard XGBoost AFT model, one tree-ensemble score `m(x)` determines the distribution of log survival time; the error distribution `F` and scale `sigma>0` are shared. Thus the model's event-risk curve is

```text
R(t | x) = F((log(t) - m(x)) / sigma).
```

At any fixed positive `t`, a smaller `m(x)` gives a larger probability. The ordering is the same for every `t`, for all three supported error distributions. Taking the percentile as an order statistic of the same development set, its threshold at year `t` is exactly the risk of **one fixed development score** evaluated at year `t`. Comparing a new score with that threshold gives the same flag at every year. A common strictly monotone recalibration within a year also preserves this result. Horizon-specific AUCs can still differ, because participants classified as cases and controls, and their weights, change across horizons.

There is a caveat for an empirical percentile that interpolates between two probability values. Its cutoff need not be the transformed interpolation of the raw scores. But anyone **outside the one interval between the two adjacent development scores used for that percentile** still has a fixed flag; interpolation can produce delayed crossings only inside that interval. Rounding or numerical saturation can also create boundary effects. A model with person-specific scales, separate horizon models that change the ranking, or new observations arriving with time need not have fixed ranks. A fixed *absolute* risk threshold is a different rule and can be crossed in a later year even with fixed ranks; that alone would not establish clinical value.

## Comparison with the reported figure

Supplementary Fig. S5A shows no warnings in the three lowest of five risk groups, warnings in 25% of the next group, and warnings in 100% of the highest group. That is exactly what a single top-quarter rule produces on five equal-size rank groups: all of the top fifth plus one quarter of the next fifth. Fig. S5B shows median warning onset at year one wherever a warning is shown. This is consistent with the fixed-ranking explanation; it is not evidence that anyone was newly detected years after baseline. The separate “risk acceleration” statistic can vary with the scalar score as the fitted curves move along the time axis; this theorem does not say those model-derived times must be identical.

The [study's public code snapshot](https://github.com/Association-ID-AD/main/tree/1b0dbcb7bbb1083fb681f71a6f3c5bb1c97bd8f2) contains a [patch](https://github.com/Association-ID-AD/main/blob/1b0dbcb7bbb1083fb681f71a6f3c5bb1c97bd8f2/risk_warning_window_patch.py) that takes a separate risk-timing script as input. That input script is absent from the public tree we checked, so we cannot verify its numerical quantile convention or whether it adds an unreported rank-changing step. The theorem is conditional on the standard AFT predictions and the published percentile definition. No private patient records, fitted scores, or source figure are redistributed.

## A separate, observable ceiling for the 10-year flag

The paper's **current high-risk** flag uses the development cohort's 90th percentile of predicted 10-year risk, not the warning rule's 75th percentile. Even allowing for rounding of age-group percentages in Table S12, at least **36,581** people received the current high-risk flag. The cohort reported 2,969 recorded Alzheimer diagnoses over all follow-up and at least 1,801 after the 10-year landmark. Even if **every** diagnosis within ten years belonged to the flagged group, no more than **3.20%** of those flagged could have a recorded diagnosis within ten years, and no more than **8.12%** over all observed follow-up. The 3.20% is rounded upward. This is a ceiling on the fraction with recorded diagnoses in this study, **not** a false-positive estimate or a population risk bound: follow-up can end before ten years and some cases can go unrecorded. Neither this ceiling nor the ranking theorem estimates utility for a screening program.

## Replay

Run `python3 aft-check.py` using the standard library. It compares analytic rank decisions with independently evaluated survival curves for each XGBoost distribution across 85 synthetic cohorts and 20 years, tests the interpolation boundary and a positive control in which scales differ, and calculates the aggregate count ceiling two ways. No external data are required for the replay.

Sources: [npj Dementia paper and supplement](https://doi.org/10.1038/s44400-026-00163-y); [XGBoost's AFT model documentation](https://xgboost.readthedocs.io/en/stable/tutorials/aft_survival_analysis.html); [Barnwal, Cho & Hocking, the XGBoost AFT implementation](https://arxiv.org/abs/2006.04920). We analyzed the paper and supplement as available on December 11, 2026.

Prepared with AI assistance. Not externally peer reviewed.
