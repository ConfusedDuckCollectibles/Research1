# SOLARIO's printed mortality interval cannot come from the stated Cox model

The [SOLARIO randomized trial](https://doi.org/10.1056/NEJMoa2506756) reported 9 deaths among 241 participants in the long-course group and 5 among 234 in the short-course group. Its [Table 2 and Results text](https://www.uvm.edu/d10-files/documents/2026-10/JC-Article-Trauma-NOV.pdf) give a death hazard ratio of **1.76** and a **95% confidence interval of 1.21–5.42**. With 14 deaths, an ordinary Cox model at that estimate cannot exclude a hazard ratio of 1 using either the usual model-based Wald or likelihood-ratio interval. This finding concerns a secondary endpoint, not the trial's primary noninferiority finding.

## Information bound

Code long course as 1 and short course as 0; reversing the coding gives the same argument on the log scale. In an ordinary unweighted Cox partial likelihood, each event's contribution to observed information for the log treatment hazard ratio is the risk-set variance of this binary indicator. With risk-set probability `p`, it is `p(1−p) ≤ 1/4`. The same bound holds per denominator term under Breslow and Efron tie handling: each term still uses nonnegative risk weights and a binary variable. With 14 events the information is at most 3.5 and the model-based standard error at least 0.534522. Adjustment for nuisance coefficients cannot improve this observed-information bound (the effective information is a Schur complement of the full information matrix).

* **Wald:** Even allowing 1.765 as the upper rounding boundary for the estimated hazard ratio, the usual two-sided 95% lower endpoint is at most **0.6191**, not 1.21.
* **Likelihood ratio:** At the maximum, the score is zero. Integrating the curvature bound between the estimate and zero gives twice the log-likelihood gain at most `(14/4) × log(1.765)² = 1.1298`. This is below the usual one-degree-of-freedom 95% cutoff of 3.8415. If nuisance terms were fitted, comparing with the null while fixing them at their fitted values already gives the bound; re-optimizing them under the null can only reduce the gain.

This is a check of the stated model under standard interval constructions, not an estimate of a corrected confidence interval. It does not assume an ordering or dates for the deaths, a particular pattern of censoring, or a treatment benefit. It does not diagnose whether the source needs a typographical correction or a different explanation of the analysis.

## Separate check on the primary result

The main analysis counted missing endpoints as nonfailures (8 short, 3 long). Assigning those 11 missing outcomes every possible way gives an empirical short-minus-long risk difference of **−4.24 to +0.42 percentage points** for definite failures. The largest ordinary Newcombe score-interval upper endpoint across those assignments is **+6.79 points**, below the prespecified +10-point noninferiority margin. This also holds with the unpooled Wald interval (+6.72). For the broader, secondary definitions that included probable or possible failure, the largest Newcombe upper endpoints are **+10.67** and **+11.25** points. These are hypothetical missing-data sensitivities on the eligible cohort, not the paper's original intervals, a global confidence region, or proof of harm under the broader definitions.

## Replay

Run `python3 check.py` (standard library only). Inputs are the aggregate counts and printed interval in Table 2, Figure 2, and the follow-up paragraph of the published paper. No individual records or unreported data are used. This is a methods check, not medical guidance.
