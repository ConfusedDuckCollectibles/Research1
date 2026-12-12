# The red-galaxy kSZ deficit survives aperture changes in a fixed-profile test

**Result:** The central luminous-red-galaxy (LRG) signal remains well below the predictions from other baryon tracers when the smallest angular aperture is dropped, when only the outer apertures are used, and when the fit uses all nine apertures. The points appear to drift farther below the predictions with increasing aperture. After including correlations between apertures, however, adding an explicit shape tilt improves neither model's fit by even one unit of chi-squared.

This separates a broad **amplitude** problem from evidence for a specific additional **shape** change. It is a fixed-template check, not a new estimate of the evidence for feedback or a claim that the two gas models are correct.

## Inputs

- [Sharma et al., arXiv:2612.12200v1](https://arxiv.org/html/2612.12200v1), Figure 3 and Appendix I. Read the nine published held-out median points from the PDF’s vector paths in the LRG panels, one for each of the S19 and S25 models. Both the prediction and the measured points in each panel are divided by the same LRG-only profile. Their ratio therefore recovers the median template relative to the observed profile without estimating the common normalization. The holding-out fit uses fast-radio-burst dispersion versus redshift and the other two galaxy samples.
- [Qu et al., arXiv:2604.19744v2](https://arxiv.org/html/2604.19744v2), [versioned Zenodo release](https://zenodo.org/records/21289019): the combined measured profile and its nine-by-nine measurement covariance. No halo-occupation, velocity-reconstruction, or prediction covariance is added to that released measurement covariance.

## Fixed-template results

An amplitude of 1 would match the full predicted level. The apertures range from 1 to 6 arcminutes.

| Apertures used | S19 amplitude | S25 amplitude |
| --- | ---: | ---: |
| Five innermost | 0.684 | 0.607 |
| Same five excluding the innermost | 0.676 | 0.599 |
| Five outermost | 0.626 | 0.568 |
| All nine excluding the innermost | 0.674 | 0.595 |
| All nine | 0.679 | 0.600 |

The released all-nine correlation matrix has condition number about 28,000. Keeping its variances fixed and shrinking its correlations toward zero also leaves the central fit below 1: the six tested fits yield 0.635–0.679 for S19 and 0.581–0.600 for S25. Using the three innermost and five outermost apertures as disjoint data vectors, the inner-minus-outer fitted amplitude is 0.029 ± 0.061 for S19 and 0.019 ± 0.056 for S25 when the cross-covariance of the two estimates is retained. These errors are conditional on the plotted prediction being fixed.

To test shape directly, multiply the template at aperture r by A + B log(r / 2.25 arcmin), where B is an additive change in the amplitude per unit natural log aperture. With the full measurement covariance, B = −0.060 ± 0.078 for S19 and −0.051 ± 0.070 for S25. The improvement is only 0.60 and 0.52 in chi-squared, respectively. The one-amplitude residual chi-squared values are 7.09 and 8.62 for eight nominal residual degrees of freedom. These are conditional fit diagnostics, not posterior-predictive probabilities. The shape test does not rule out smaller tilts, other shape changes, or separate physical effects at different scales.

## What this does not settle

Appendix I fit five innermost apertures using draws from the predictive distribution and a broader uncertainty model; its S19 result was 0.66 with asymmetric uncertainty and a reported 2.3-sigma deficit. Here the median is fixed and only the released measurement covariance is used. The 0.684 fit is **not** a replication or replacement of that posterior. We do not attach a new significance to the amplitude departure. The observed offset could still reflect a common calibration shift or a mismatch in the predicted gas distribution, rather than any particular feedback model. This check is distinct from the [single redshift-slice test](../lrg-redshift-amplitude/).

## Replay

Python 3 with NumPy and PyMuPDF. Using the same public files (do not commit them):

```sh
curl -fLsS https://arxiv.org/pdf/2612.12200v1 -o paper.pdf
curl -fLsS 'https://zenodo.org/records/21289019/files/fig13_14_redshift_profiles.npz?download=1' -o profile.npz
python audit.py paper.pdf profile.npz
```

Hashes are pinned in the script. Covariance solves and independent Cholesky-whitened least squares match for every aperture cut and stress check. The tilt improvement is also checked by the coefficient covariance. No third-party data or figures are redistributed. Independent AI-assisted analysis; not externally peer reviewed.
