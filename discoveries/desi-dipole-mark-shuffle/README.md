# Does shuffling galaxy brightness preserve the noise of a cosmological dipole?

**Not quite, even if the observed parent density field is held fixed.** In an ideal linear multi-tracer model, randomized brightness labels remove an extra noise term created by the real groups' different clustering biases. For five equal groups where only the brightest is more biased, that term can raise the standard error by **at most 5.4% if its bias is twice the others'**. This is a conditional sensitivity bound, not an estimate of the error in DESI.

## Why this matters

[Zhenjie Liu's Dec. 6, 2026 preprint](https://arxiv.org/abs/2612.09545v1) reports a galaxy-clustering dipole relative to the relativistic prediction: amplitude 1.01, spatial-jackknife error 0.24, and systematic error 0.07. Its second test permutes galaxy brightness within fixed ranking regions and redshift blocks and finds three of 20,000 draws at least as large as observed. Appendix B explains that this preserves parent clustering while disrupting its association with brightness. That is different from an amplitude-zero universe in which populations still cluster with different linear biases. The existing [Hall–Bonvin covariance](https://arxiv.org/abs/1609.09252) and the [Euclid covariance discussion](https://doi.org/10.1051/0004-6361/202452531) include shot-noise–sample-variance cross terms. Here we isolate the piece lost in an ideal mark shuffle and bound its size jointly over the four nested cuts.

## Calculation

Take independent, proper complex Gaussian modes with tracer amplitudes Xᵢ = bᵢδ + εᵢ, real effective even-mode clustering biases bᵢ, matter power P, and independent shot powers N₀/fᵢ, where fᵢ is the fraction in group i and N₀ is the parent shot power. The common parent amplitude is Y = Σ fᵢ Xᵢ, with variance Q = P b̄² + N₀. For each nested split let Bₖ and Fₖ be the respective fraction-weighted bright and faint mean amplitudes. Write Dₖ = Bₖ−Fₖ, with bias contrast dₖ, and S for the shot-noise covariance matrix of the four Dₖ. Their shot-noise covariance with Y is zero.

Each imaginary cross-product is Im(BₖFₖ*) = Im(DₖY*). Conditional on Y, D has a mean proportional to Y with real coefficient, which therefore adds nothing to the imaginary part. Its residual covariance is

    Cov(D | Y) = S + (P N₀ / Q) d dᵀ.

The conditional covariance of the imaginary products is this matrix times |Y|²/2. Averaging over Y gives C = Q S/2 + P N₀ d dᵀ/2. The ideal permutation null equalizes the tracer biases while preserving their fractions and the parent, dropping the positive rank-one term. It can therefore be narrower even apart from holding the large-scale realization fixed. This comparison assumes the real biases and the same shot-noise law under the physical amplitude-zero null, not that labels are exchangeable under that null.

For any fixed linear compression, Cauchy–Schwarz bounds the physical/shuffled **variance** ratio by 1 + (P N₀/Q) dᵀ S⁻¹ d. The four nested contrasts span the five groups' zero-sum contrasts. In weighted whitened coordinates, their span is the orthogonal complement of (√fᵢ); the squared norm of the projected vector (√fᵢ bᵢ) is Σ fᵢ(bᵢ−b̄)². It follows that

    variance ratio ≤ 1 + P Σ fᵢ (bᵢ−b̄)² / (P b̄² + N₀)
                   ≤ 1 + [weighted coefficient of variation of b]².

The first bound is attained in this ideal model by a compression proportional to S⁻¹d. Known split normalization factors can be absorbed into the compression. The same upper bound holds mode by mode, or after a sum of independent modes using the largest mode-specific bound.

## How large could this one term be?

The table sets the four fainter biases to one and the brightest to r. It uses the high-number-density limit, so it overstates this correction if shot noise is substantial, even within the toy model.

| Brightest-to-other bias ratio r | Maximum standard-error multiplier | Minimum centered Gaussian z in this model |
|---|---:|---:|
| 1.5 | 1.016 | 3.57 |
| 2.0 | 1.054 | 3.44 |
| 3.0 | 1.152 | 3.15 |
| 4.0 | 1.250 | 2.90 |

The reference centered z is (1.01−0.077)/0.257 = 3.63 from the paper's rounded permutation mean and scatter. This is not the authors' uncentered amplitude/scatter ratio (~3.95), nor their empirical tail: the latter is approximately 0.00020 using the plus-one convention, and no Gaussian assumption is needed to count the published exceedances. The centered Gaussian number is only an illustrative calibration of scale. To move 3.63 down to 3.0 by the missing variance term alone in this example, the bright group would have to be at least about 3.58 times more biased than the other four. That ratio is **not** inferred from DESI.

This is not a recalculation of the spatial jackknife, the reported permutation tail, or the dipole. The real analysis uses specially weighted pairs, a survey window, redshift-block ranking, radial-integral-constraint corrections, wide-angle effects, and data-dependent covariance weights, none of which is reproduced by this common-window model. The toy bound is not an upper bound on all survey effects. A survey-level check would use amplitude-zero mocks that retain the observed groups' even clustering differences, then apply the same estimator and window to the mocks.

**Replay:** run the Python script with NumPy installed. It verifies the projection identity for unequal group fractions, the variance bound and an attaining compression, and independently checks unconditional and fixed-parent covariance with Gaussian simulations.
