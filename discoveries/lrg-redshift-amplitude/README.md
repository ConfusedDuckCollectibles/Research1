# Can the suspect DESI redshift slice explain the kSZ amplitude deficit?

**Not in a test using the released profiles.** Replacing the southern-sky profile in the suspect slice with the measured northern one changes the fitted amplitude by about −0.02. Dropping the entire slice changes it by about +0.01. Closing the reported gap would require a change of +0.34. This tests a specific measurement explanation; it does not establish why the datasets differ.

[Sharma et al., arXiv:2612.12200v1](https://arxiv.org/html/2612.12200v1) report that the signal from luminous red galaxies is about 0.66 times the prediction from their other probes. Section V.1 flags the south of the 0.6 < z < 0.8 slice as a possible source of the deficit. Their Appendix J compares the two halves of the sky across all redshifts, but does not cut that particular slice. [Qu et al., arXiv:2604.19744v2](https://arxiv.org/html/2604.19744v2) note that the North–South discrepancy is most visible at large angular apertures. We checked where that discrepancy can affect the amplitude fit.

## What changed

The released full profile is closely reproduced either by weighting the four measured redshift-bin profiles by galaxy counts (0.25 in the covariance-weighted residual norm) or by fitting four positive coefficients (0.17). Both give nearly the same answer. The published bin-specific cap profiles are used to estimate the southern contribution. The replacement shifts the first three measured apertures by **1.12%, 0.87%, and 0.62%** using the fitted weights; the corresponding S19 held-out medians from Figure 3 are approximately **48%, 56%, and 53%** above the measured signal.

| Scenario | Five-aperture change, profile weights | Change, count weights |
|---|---:|---:|
| Replace only the southern profile in the suspect slice | −0.020 | −0.019 |
| Omit the whole slice and reweight the others | +0.012 | +0.013 |

We reconstructed the central S19 prediction relative to the published data from Figure 3, then used generalized least squares with the five innermost apertures and the public measurement covariance. A separate Cholesky-whitened calculation verifies the fitted coefficients. Across the tested ±2-pixel perturbations in the digitized coordinates, the change remained −0.024 to −0.015 for the replacement, and +0.005 to +0.019 for the omission (rounded). Fitting only the three innermost apertures gave a larger positive change for omission, but only +0.024 to +0.025. The redshift cut is not the same as changing the velocity calibration in every slice.

## Scope

This is an empirical, central-value sensitivity test. It uses approximate profile recombination, a digitized S19 median, and the released measurement covariance, not Sharma et al.'s full covariance or model draws. It does not refit the halo occupation model for the cut sample, estimate a new tension significance, or change the reported matter-power suppression. Those steps require a cut-specific halo prediction and uncertainty propagation. The result disfavors the measured anomaly in that one slice as the sole explanation for the central deficit in this fixed-profile comparison. It does not rule out a different calibration or a different gas model.

Reproduce with Python 3 and NumPy: `python audit.py`. It fetches two versioned archive entries from [Qu et al.'s Zenodo v2 deposit](https://zenodo.org/records/21289019) and checks their published checksums. No third-party data or figure is copied into this repository.

Original Research1 analysis using AI assistance. Not externally peer reviewed.
