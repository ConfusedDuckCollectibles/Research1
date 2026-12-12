# The Euclid halo-shape north–south check differs by galaxy type

**Independent consistency check, not peer reviewed.** In Euclid's first halo-shape analysis, the northern and southern fields agree for the early-type galaxy sample. For late types, the same paragraph reports a difference of **4.22 times its quoted uncertainty** but describes the fields as agreeing within their error bars. The printed numbers and that interpretation cannot both be right. This flags the late-type comparison for clarification; it does **not** invalidate the early-type result.

Source: [Csizi et al., arXiv:2612.06413v1](https://arxiv.org/abs/2612.06413v1), §5.2, Figures 6 and 7. The paper measures a quadrupole aligned with the visible galaxy, expressed as an aligned ellipticity ratio, not a direct average of the halo shape alone.

| Sample | Printed northern minus southern estimate | Difference / quoted uncertainty |
|---|---:|---:|
| Early type | +0.015 ± 0.035 | 0.43 |
| Late type | +0.430 ± 0.102 | 4.22 |

Rounding both late-type numbers at the printed precision cannot reduce the ratio below 4.19. If the quoted uncertainty acts as one Gaussian standard error, the associated nominal, unadjusted two-sided probability under equality is about 0.000025. The paper does not give individual field estimates and covariances in the paragraph. This check cannot tell whether the printed difference is a typo, whether the fields differ in composition, or whether any instrument or modeling effect caused a discrepancy.

## Which inferences survive?

- **Early-type signal:** Inverse-variance weighting the nine plotted bin values, with symmetric errors estimated by averaging the two printed bars, gives **0.1455 ± 0.0146** under zero cross-bin covariance, close to the paper's **0.145 ± 0.015**. Keeping those weights fixed, even the largest standard deviation allowed by the same marginal standard deviations and arbitrary cross-bin correlations is **0.0411**. The measured mean is **3.54** times that worst-case standard deviation. Excluding the lowest redshift slice gives **0.1352**, or **3.31** in the same worst-case error units. These are covariance sensitivity ratios, not substitutes for posterior probabilities, a measured covariance, or tests of shared systematic bias.
- **Late-type signal:** The same extraction gives **0.1012 ± 0.0508** under zero cross-bin covariance, close to the printed **0.100 ± 0.051**. Removing the lowest redshift slice yields **0.0199 ± 0.0687**, reproducing the paper's reported sensitivity. The late-type pooled estimate is therefore not strong evidence for a nonzero alignment on its own.
- **Early versus late is a different question:** The two published pooled centers differ by **0.045**. If their printed widths are treated as marginal standard deviations, even perfect positive cross-sample correlation gives a difference standard deviation of **|0.051−0.015|=0.036**, so the observed difference is at most **1.25** such error units. The samples also use different stellar-mass ranges; this calculation does not estimate a morphology effect at fixed mass or redshift.

The maximum cross-bin variance follows directly from Cauchy–Schwarz: with normalized weights \(a_i\) and marginal standard deviations \(s_i\), \(\operatorname{Var}(\sum_i a_i X_i) \le (\sum_i |a_i|s_i)^2\). Perfectly positively correlated standardized errors attain the bound for the positive weights used here. Modeling an additive systematic common to all bins would require separate data; this bound cannot limit such a bias.

## Reproduce

Run `python3 check.py` from this directory. It uses only the scalar values printed in Figures 6 and 7 and in §5.2, with no external packages or patient or restricted data. A separate JavaScript calculation agreed on the bin-weighting and covariance diagnostics. The source PDF and HTML independently render the same north–south figures. No raw lens or source catalog fits, null tests, sky-region covariances, or new dark-matter shapes are claimed. Analysis and original checker prepared with AI assistance.
