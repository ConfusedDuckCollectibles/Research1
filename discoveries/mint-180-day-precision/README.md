# A precision bound for the 180-day transfusion mortality estimate

**Result.** A 95% hazard-ratio interval of **1.05 to 1.11** cannot be obtained from the usual unweighted, information-based Cox analysis of a binary randomized strategy in **4,266 people**, even if all 4,266 had died. This audit concerns one reported secondary endpoint in a [patient-level meta-analysis of transfusion strategies after myocardial infarction](https://doi.org/10.1056/EVIDoa2400223). It does not estimate a corrected pooled interval, establish that the treatments are equivalent, or provide clinical advice.

**In plain language:** The study estimated that the rate of dying among people still alive at any given time was about 8% higher in one group. The issue is not that estimate. It is how precisely the study says it knows the number. Under the usual version of the method it describes, the uncertainty range is narrower than even a much larger number of deaths would permit.

## Published inputs and reproducible checks

- [Carson et al., NEJM Evidence](https://doi.org/10.1056/EVIDoa2400223), [full author manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC12367329/): 4,266 participants across three trials contributed to follow-up at 180 days; the reported cumulative all-cause mortality was 20.5% versus 19.1% for restrictive versus liberal assignment. The reported hazard ratio was 1.08 (95% CI 1.05–1.11). The Methods describe Cox regression with trial-specific random effects.
- [Simon et al., Circulation](https://doi.org/10.1161/CIRCULATIONAHA.124.069917): MINT contributed 3,504 participants and reported 376 and 353 deaths by six months. Its own Cox hazard ratio was 1.07 (95% CI 0.93–1.24). If the pooled MINT contribution had those same deaths, at most 729 + (4,266 − 3,504) = **1,491** deaths could have entered the pooled fit, deliberately counting every non-MINT participant as a death. This is an upper bound, not a reconstructed count. The main width check below does not depend on this MINT input.

| Diagnostic on the log hazard-ratio scale | Result |
|---|---:|
| Width of the printed interval | 0.05557 |
| Largest true width even allowing both endpoints to round outward | 0.06484 |
| Smallest conventional Cox Wald width with 4,266 deaths | 0.12003 |
| Minimum number of deaths required for the printed width, allowing rounding | 14,621 |
| Smallest conventional width at the generous 1,491-death ceiling | 0.20303 |

At that 1,491-death ceiling and at the largest hazard ratio compatible with rounding to 1.08 (1.085), the highest possible lower Wald limit is **0.9803**. A conventional one-degree-of-freedom profile likelihood-ratio interval also **would include 1** under the same assumptions: its maximum possible statistic at the null is 2.4808, below the standard 95% cutoff of 3.8415. These are bounds, not a replacement hazard ratio or a replacement confidence interval.

## Why the bound applies

Let x ∈ {0,1} be assignment, β the common log hazard ratio, and D the number of deaths. Holding other parameters fixed, a standard Cox log partial likelihood adds one comparison per death. Each comparison contributes at most 1/4 to the negative second derivative in β: the contribution is the variance of x under the reweighted risk set, p(1−p). This remains true when risk sets are stratified and with the usual Breslow or Efron handling of ties. In Efron's case each of the D denominator terms is still a sum of exponentials with nonnegative weights. The connection between the number of events and precision is classical: [Schoenfeld (1983)](https://pubmed.ncbi.nlm.nih.gov/6354290/).

If trial effects are integrated out of the conditional partial likelihood, fixing their distributional parameters, the marginal log curvature is the expected conditional curvature **plus** the variance of the conditional score. The latter is nonnegative, so the negative curvature still cannot exceed D/4. Equivalently, simply penalizing nuisance trial effects does not add information to β. Estimating regular nuisance parameters cannot increase the profile information for β over its fixed-nuisance diagonal. Thus the standard error from the information matrix is at least 2/√D, and a two-sided 95% Wald interval on the log scale has full width at least 4 × 1.95996/√D.

For the likelihood-ratio bound, hold nuisance parameters at their fitted values and integrate the curvature from the joint maximum, where the slope in β is zero. The log-likelihood drop to β = 0 is at most D β-hat²/8. Profiling nuisance parameters at the null only reduces the drop. This gives an upper bound on twice the drop of D β-hat²/4.

[SAS implementation and ties follow-up](sas-and-ties.md): checks the documented default frailty covariance and both exact continuous and discrete tied-event methods.

## Limits and what would resolve it

The audit applies to inference derived from an ordinary, unweighted Cox partial likelihood, including the exact nuisance-only mixing argument above. It does **not** constrain every number a sandwich estimator, small-cluster procedure, approximate fitting algorithm, informative treatment prior or nonstandard weighting scheme might return. It also does not identify what modeling, reporting, or programming choice produced the printed interval. The published Methods name a random-effects Cox model; the aggregate data do not expose enough of the variance implementation or patient-level risk sets to reproduce that specific fit. Clarification of the actual model, tie handling, event counts and variance calculation would settle the discrepancy. The paper also cautions against interpreting its secondary confidence intervals as multiplicity-adjusted tests.

The [AABB guideline evidence table](https://doi.org/10.7326/ANNALS-25-00706) primarily reports 30-day mortality, a different endpoint. This check does not revise it or the paper's primary composite or cause-specific results.

Run `python3 precision.py` and `node independent-check.cjs`. Both use only the published numbers above. The first also checks the central inequalities by integer arithmetic; the second uses numerical quadrature rather than the same log calculation and tests the mixed-likelihood identity on synthetic risk sets. No participant records are included or claimed. This research note was AI-assisted and has not been peer reviewed or confirmed by the study investigators. No claim of priority.
