# Two consistency checks on Euclid DR1 halo flattening

In [Csizi et al., arXiv:2612.06413v1](https://arxiv.org/abs/2612.06413v1), the printed north–south split for late-type galaxies differs by about **4.2 quoted standard errors**, although the text describes the split as consistent. A second check finds that the printed cross-shear phase does not reproduce the angular dependence derived later in the paper. Both checks concern the public write-up. They do not independently re-estimate the reported 9.9σ early-type signal.

## The north–south split

[Section 5.2, PDF page 12](https://arxiv.org/pdf/2612.06413v1#page=12) reports north minus south differences of 0.015 ± 0.035 for early types and 0.430 ± 0.102 for late types. Their absolute ratios to the quoted uncertainties are 0.43 and 4.22, respectively. If those uncertainties are one-standard-error scales and a Gaussian approximation applies, the corresponding late-type interval is roughly 0.230 to 0.630 at 95%, with a nominal two-sided tail probability of about 0.000025. This is not a survey-wide significance claim or a multiple-testing adjustment. It just tests the stated comparison with zero using the printed numbers.

At least one of the printed late-type difference, its uncertainty, or the statement of agreement needs clarification. We do not know whether the values reflect a typo or a real split, and did not find separate north/south likelihoods or fits in v1 to distinguish them. The early-type split is consistent with zero on the same check. Also, the full-sample early- versus late-type point estimates (0.145 and 0.100) differ by only 0.85 standard errors if independent, and at most 1.25 under any correlation if their quoted marginal 1σ uncertainties are used. That is a descriptive uncertainty check, not a morphology-matched comparison.

## The cross-shear phase

In [equations (12)–(23), PDF pages 3–4](https://arxiv.org/pdf/2612.06413v1#page=3), let θ be the source position angle relative to the lens light and Q be the cross-component quadrupole amplitude, including the aligned ellipticity. Equations (19) and (23) together give a cross component proportional to Q sin(2θ) after symmetric misalignment averaging; equation (12) projects onto sin(2θ). Substituting equation (23) into the printed equation (13), however, gives Q cos(2θ+π/4). This contains a cosine component absent from the derivation. For comparison, the earlier [KiDS analysis by Georgiou et al., Eq. (10)](https://www.aanda.org/articles/aa/pdf/2021/03/aa37405-19.pdf), writes the cross term with a π/2 phase inside the doubled angle (overall sign depends on convention). Its sine coefficient is −Q/√2 rather than Q: the sign reverses and the magnitude is smaller by about 29%, even with uniform angular coverage. The supplied replay checks the Fourier projection on a uniform grid against those analytic values. This is a check of equations, not a correction factor for the reported halo measurement. The text says the fit uses the radial response of equations (22) and (23), so equation (13) might be a notation error only.

## Reproduce and interpret

Run `python check.py` (standard library only). The input numbers and equations are all in the [version-pinned preprint](https://arxiv.org/html/2612.06413v1). No Euclid catalogue, fit code or private data are used.

The two-point statistic measures projected ellipticity coupled to alignment, not intrinsic halo shape by itself. Nothing here demonstrates sky-dependent dark matter, overturns the early-type detection, or settles a gravity model. This is an AI-assisted consistency audit, not externally peer reviewed.
