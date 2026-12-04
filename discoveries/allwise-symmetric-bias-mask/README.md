# Could a symmetric survey bias explain the AllWISE cosmic dipole?

**A bias as large as the measured ecliptic-latitude trend cannot, by itself, reproduce the reported AllWISE dipole if it affects opposite sky directions equally.** Under the published mask and fit, the required bias is about three times larger. This result is about one proposed source of measurement error, not evidence by itself for a preferred direction in the universe.

## Results

[Lee et al., v2](https://arxiv.org/abs/2608.06458v2) report a fractional count dipole of 0.0185 before ecliptic correction and 0.0154 after it (Table 2). The rest-frame CMB prediction for those counts is about 0.007 (Table 1) and points in a different direction. We ask what *multiplicative* completeness pattern could convert a sky with the predicted dipole into either of the two reported point estimates. The only fixed symmetry is that completeness agrees at opposite directions; it need not be linear, smooth, or even a function of latitude.

| Test | Raw point estimate | Corrected point estimate |
| --- | ---: | ---: |
| Published CMB-driven count dipole, reconstructed HEALPix mask | At least 14.69% | At least 12.79% |
| Range across both mask samplings and small image registration shifts | 13.94% to 14.75% | 12.13% to 12.83% |
| CMB-driven count amplitude anywhere from 0 to 0.012, and up to 100 uncertain mask cells | At least 10.91% | At least 9.18% |

Numbers are **lower bounds** on the largest absolute departure from 1 of a rescaled completeness multiplier, not on the fraction of lost catalog entries or on the significance of the tension. The rescaling fixes the fit's arbitrary monopole to 1. The published linear ecliptic-latitude trend in Section V.1 is less than 4.7% on the same scale. Applying that trend directly to the motion-only model gives a fitted raw amplitude near 0.0088 rather than 0.0185.

## Why the bound works

On the retained pixels, put 1 and the three Cartesian direction components in the columns of a matrix X. The fit in Eq. (13) is ordinary least squares on these four columns. If the kinematic dipole vector is c and the observed point estimate is d, write the fitted monopole and dipole coefficients as b = (1,d). Before applying a completeness multiplier, the input map is y0 = 1 + n·c at each direction n. Write the multiplier as 1 + h(n), where |h| ≤ r. The fit normal equations require

```
Xᵀ X [(1,d) - (1,c)] = Xᵀ diag(y0) h.
```

Take the inner product with any fixed four-vector a. Group the right side by antipodal direction pairs, including singletons where the opposite pixel was masked: h takes the same value throughout a group. The resulting left side is at most r times the sum of the absolute group coefficients. Dividing gives a certified lower bound on r for that finite reconstructed mask. For the mask sensitivity calculation the certificate stays fixed: each changed pixel changes the numerator and the denominator by at most the absolute contribution of that pixel. The program uses the sum of the largest such contributions for each allowed number of changed pixels. The numerator is affine and the denominator convex in the input CMB amplitude, so only the two ends of the tested amplitude interval are required for that conservative bound.

## Reproduce

Run `OPENBLAS_NUM_THREADS=1 python replay.py` with NumPy and Pillow installed, or pass a local copy of [the paper's original Figure 3 PNG](https://arxiv.org/html/2608.06458v2/paper/figure3.png). The script verifies its hash. [Saved results](results.json) use two grid constructions: the 49,152 HEALPix RING centers and an independent equal-area longitude/latitude-area quadrature up to 1,411,200 full-sky points. They sample the same published figure, not independent telescope data. The nominal extraction retains 47.38% of the sky, close to the reported 47.4%. The study's actual analysis mask is not recovered byte-for-byte. The 100-cell condition is a sensitivity test, not a verified bound on digitization error.

## What remains open

This is a deterministic test of reported point estimates, not a re-estimation of their uncertainties or a fit to the full source catalog. Asymmetric completeness, local astrophysical structure, noise, and combinations of those causes remain possible. It does not determine how likely the measured dipole is under any of these models. The raw estimate is the cleaner test because the corrected figure contains the authors' weighting. Related studies already discuss mask parity and higher-mode leakage (for different CatWISE samples): [Bashir et al.](https://doi.org/10.3847/1538-4357/ae6588), [CatWISE clustering analysis](https://doi.org/10.1093/mnras/stag201), and [simulation-based ecliptic-bias analysis](https://doi.org/10.1093/mnras/stag248). This note adds a figure-specific quantitative bound that does not assume a particular symmetric bias shape. AI-assisted independent audit; not externally peer reviewed.
