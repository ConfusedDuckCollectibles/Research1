# Follow-up: SAS shared frailty and alternative handling of ties

This supplements the [180-day precision audit](README.md); it does not estimate a new treatment effect.

## What SAS documents

The [paper’s methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12367329/) name SAS 9.4 and a Cox model with trial-specific random effects. The [SAS/STAT 14.2 PHREG manual](https://support.sas.com/documentation/onlinedoc/stat/142/phreg.pdf) documents the default lognormal shared frailty (pp. 6881–6882, 6942–6945). The penalty depends on the random effects and their variance, not the common treatment coefficient. SAS uses the inverse of the final negative Hessian of the penalized partial log likelihood as the joint coefficient covariance. Its hazard-ratio Wald limits use the log scale (pp. 6908–6909); its ordinary empirical sandwich option and profile-likelihood hazard-ratio limits are unavailable in PHREG's RANDOM analysis (p. 6942). This is a documented standard implementation, not evidence of which command the authors ran.

Write H for the penalized negative Hessian, I for the unpenalized one, and e for the unit vector for the shared log hazard ratio. Because the penalty is independent of that coefficient, He = Ie. Therefore eᵀHe = eᵀIe ≤ D/4 for D deaths and Breslow/Efron ties. For a positive-definite fitted information matrix, Cauchy–Schwarz gives eᵀH⁻¹e ≥ 1/(eᵀHe). This does not require the outer-loop approximation used to estimate the frailty variance to preserve the curvature bound. Even the model-based matrix H⁻¹IH⁻¹ in SAS’s discussion of adjusted test degrees of freedom obeys the same bound: eᵀIH⁻¹e = 1, so 1 ≤ (eᵀIe)(eᵀH⁻¹IH⁻¹e) by Cauchy–Schwarz in the positive semidefinite I form. An arbitrary empirical sandwich matrix need not obey it.

## Other tie methods

The same SAS manual distinguishes exact continuous-time ordering and discrete tied-set logistic analysis (pp. 6890–6893).

- **Continuous exact:** Each possible ordering of d tied deaths contributes d ordinary binary-risk-set comparisons, with negative log curvature at most d/4. The probability for the unordered block sums over such orderings. Its log curvature equals the average log curvature of the orderings plus the nonnegative variance of their log slopes. The resulting negative curvature is still at most d/4.
- **Discrete tied subsets:** A block normalizer sums positively weighted size-d subsets. Its log curvature is the variance of X, the treated count in a sampled subset. Inclusion indicators for distinct people are nonpositively correlated: remove the two people and let E_j be the jth elementary symmetric sum of the remaining rates. The product of the two “one included” cells minus the product of the “both” and “neither” cells is a positive multiple of E_(d−1)² − E_(d−2)E_d ≥ 0 by Newton’s inequalities. Therefore Var(X) ≤ E[X], and similarly Var(d−X) ≤ d−E[X]. Their common variance is at most d/2.

Allowing both reported endpoints to round outwards gives a maximum log width of 0.06484. Even the weaker discrete information bound would require at least **7,311 deaths** to obtain that width under the usual two-sided 95% Wald construction. Only 4,266 people were eligible. Neither check needs the actual pooled death count or assumes the published point estimate is wrong.

Run the companion ties-check.py with Python 3 for exact-arithmetic synthetic checks. No patient-level data, author code, or SAS run is represented. This note was AI-assisted, is not peer reviewed, and provides no clinical advice.
