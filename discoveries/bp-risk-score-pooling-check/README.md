# Pooling imputed risk scores can reverse a subgroup result

**A randomized study can show an apparent risk increase in a low-risk subgroup even when treatment lowers risk for everyone in the example.** This happens in an exact synthetic test when a baseline characteristic is missing, the imputation uses later outcomes, and the analyst averages each person's imputed risk scores before deciding who belongs in the subgroup. The randomization and the imputation probabilities in the example are both correct.

## Why test this?

[Bidel et al. (NEJM, 2026)](https://doi.org/10.1056/NEJMoa2607848) analyzed blood-pressure lowering across ten risk groups. In the [Supplementary Appendix](https://waltersport.com/wp-content/uploads/2026/11/NEJM-Blood-Pressure%E2%80%93Lowering-Treatment-across-the-Cardiovascular-Risk-Spectrum-Bidel-et-al.-2026.pdf#page=13), Method S2 describes five imputations using treatment assignment and subsequent cardiovascular events as auxiliary variables. Method S3 describes pooling predicted risks for each person and then using the pooled risks to define deciles. Table 1 reports 11,568 of 35,744 people in the lowest decile missing total cholesterol, about 32.4%.

Using observed outcomes to impute missing baseline covariates can be appropriate. The distinction here is what gets pooled: **five completed subgroup analyses** or **five scores before a single hard subgroup assignment**. The latter makes the assigned group depend in part on information observed after randomization. This is different from merely overfitting the baseline-risk model. The test below gives that model and the imputation process the correct probabilities, without fitting them to data.

## Exact test

In an illustrative two-stratum randomized population, the control risks are 2% and 6%; treatment lowers them to 1.9% and 3%. The stratum is missing completely at random for a third of people. For a missing stratum we draw five labels from the exact distribution given treatment and outcome. Each label implies the corresponding true **control** risk, 2% or 6%. We select people with an average score below 4%, which requires at most two high-risk labels. For records with a known stratum the score is unchanged. A fully observed higher-risk group can be added to put exactly 10% of the population below the cutoff; it does not affect any low-group risks.

| Rule | Control event probability | Treatment event probability | Treatment/control risk ratio |
|---|---:|---:|---:|
| True baseline group below 4% | 2.000% | 1.900% | 0.950 |
| Group formed after averaging five imputed scores | 1.606% | 1.751% | 1.090 |

Selection rates in the two arms of the two-stratum population are nearly identical, 50.10% and 50.01%. Marginal arm balance therefore does not diagnose the problem. The selected group has about 33.4% originally missing strata. The exact code verifies the calculation both by a conditional binomial formula and by enumerating all completed-label paths. Doing the grouping inside each completed analysis instead restores the true subgroup event probabilities in this population calculation.

## What this does and does not establish

This is a counterexample about a workflow, **not a reanalysis of any patient's data, an estimate of bias in the trial meta-analysis, or a treatment recommendation**. The examples use fixed-horizon binary risks, not the paper's Cox models. They do not establish the direction or size of any bias in the published deciles. The published lowest-decile hazard ratio is 0.85 (95% CI 0.68–1.06); this note does not challenge the aggregate randomized evidence.

A direct diagnostic would rerun subgroup assignment and treatment-effect estimation separately within each completed dataset, then pool estimates and uncertainty, and compare with an analysis using a prespecified outcome-blind baseline score. Report changes in decile membership and arm-specific risks, especially for people with imputed covariates. Do not simply remove the outcome from the imputation model and assume the replacement is valid. The distinction between pooling before and after an analysis also occurs in other settings; see [Nguyen and Stuart's analysis of within and across imputation for propensity scores](https://academic.oup.com/aje/article/193/10/1470/7691217) and the [PATH Statement on treatment-effect heterogeneity](https://pmc.ncbi.nlm.nih.gov/articles/PMC7531587/).

## Replay

Run `python3 check.py`. It uses only the Python standard library; probabilities and identities are computed as exact fractions. No clinical data or original figures are redistributed.

Independent AI-assisted methodological note; not externally peer reviewed.
