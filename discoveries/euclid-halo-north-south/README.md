# A north–south check in Euclid’s first halo-shape measurements

**The preprint’s late-type galaxy split is 4.22 quoted standard errors apart, not within the quoted errors.** The early-type split is 0.43 standard errors apart. A separate replay of the figure labels recovers the strong all-sky early-type result and the much weaker late-type result. This is an audit of the reported summaries, not a new measurement of halo shape.

## What was checked

In [Csizi et al., arXiv:2612.06413v1, §5.2, PDF p. 12](https://arxiv.org/pdf/2612.06413v1#page=12), the north-minus-south differences in the halo-to-light aligned ellipticity statistic are:

| Galaxy sample | Printed difference | Difference / printed uncertainty |
|---|---:|---:|
| Early type | +0.015 ± 0.035 | 0.429 |
| Late type | +0.430 ± 0.102 | 4.216 |

The accompanying conclusion says the differences are consistent within uncertainties. For the late-type split, ordinary three-decimal rounding still gives a range of 4.190–4.241 standard errors. If the quoted error represents one Gaussian standard deviation, the two-sided *nominal*, unadjusted p-value is about 0.0000249 and the 95% interval is +0.230 to +0.630. The authors use the split in [Appendix F](https://arxiv.org/html/2612.06413v1) to argue that differences between the fields do not materially affect their analysis. The printed numbers do not support that argument for the late-type subsample. The value is the same in the compiled PDF, rendered HTML and submitted TeX, so it is not a PDF extraction artifact. It could still be a typo in the submitted manuscript. We did not recover separate field estimates or their covariance and cannot distinguish a reporting error, selection or calibration effects, chance, or a real sky difference. No conclusion about a directional difference in dark matter follows.

## What holds up

The nine labels per sample in source Figures 6 and 7 give an independent arithmetic check. Symmetrizing each asymmetric error by its mean and applying fixed inverse-variance weights reproduces the all-sky values approximately, using only the figures’ rounded numbers:

| Sample | Replayed value | Diagonal-error z |
|---|---:|---:|
| Early type, all bins | 0.14551 ± 0.01461 | 9.96 |
| Late type, all bins | 0.10124 ± 0.05075 | 1.99 |
| Late type, 0.2 ≤ z < 0.4 | 0.19918 ± 0.07534 | 2.64 |
| Late type, 0.4 ≤ z < 0.8 | 0.01988 ± 0.06867 | 0.29 |

Correlations between bins could change the nominal all-sky significance. Holding the replay’s point estimate, marginal errors, and weights fixed, even perfect positive correlation across all nine early-type bins gives a nominal z of about 3.54. This follows from the covariance bound \(|C_{ij}| \leq \sigma_i\sigma_j\), which gives a maximum standard deviation of \(\sum_i w_i\sigma_i/\sum_i w_i\) for nonnegative weights. This sensitivity bound does not cover systematic shifts or incorrect marginal errors.

Finally, a clear early-type detection and an unclear late-type detection do not themselves establish a difference between morphologies. For the two all-sky printed summaries, the estimated early-minus-late difference is 0.045; the standard error of the difference cannot be smaller than |0.051 − 0.015| = 0.036 for any valid covariance with those marginals. Thus the direct contrast is at most 1.25 nominal standard errors (at most 1.32 allowing printed rounding). This comparison describes those samples, not a matched morphology effect. The aligned statistic depends on both halo ellipticity and orientation, so it does not directly compare intrinsic halo shapes.

## Reproduce

Run `python3 replay.py` (standard library only). The CSV transcribes the numeric annotations on Figures 6 and 7, with rows in panel order. The primary PDF and TeX can be obtained from [arXiv PDF v1](https://arxiv.org/pdf/2612.06413v1) and [arXiv source v1](https://arxiv.org/src/2612.06413v1); no manuscript or plots are redistributed here. PDF SHA-256: `65c059be13a55e697df2cd4a3f6923299da2c8d393d43686e5c93ca3ec21132b`. Source archive SHA-256: `91ad791adbce4e134feda066ac5ae69fee9b1184b03542d65ae9f87f9558229e`. The arithmetic was independently checked in JavaScript and Python. Not externally peer reviewed. Checked December 8, 2026.
