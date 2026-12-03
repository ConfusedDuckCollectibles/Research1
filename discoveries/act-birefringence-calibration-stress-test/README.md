# How much does a shared telescope-angle error change the ACT axion comparison?

**Finding.** Two axion mass examples that fit the published Atacama Cosmology Telescope (ACT) spectra worse than a constant rotation have essentially no spectral fit disadvantage in a matched stress test once the detector-angle model allows an additional shared uncertainty of 0.08°. The full objective still favors constant rotation at that setting, because the objective also charges for changing the instrument angles. This is a sensitivity test, not evidence that ACT has such an error, that either axion mass exists, or that the original paper's posterior exclusions are wrong.

The physical question is whether the earliest light's polarization was rotated by something in the universe, such as an axion-like field. Rotating the telescope's polarization reference can make the same constant-looking pattern. The [recent mass analysis](https://arxiv.org/abs/2611.37678v1) includes independent optics-based angle errors. It reports that two illustrative mass values, in log10(eV), of −27.82 and −27.33 give worse spectral fits than constant rotation (data chi-square gaps +5.77 and +5.90). Its Table II also separates the calibration prior penalty. The paper explicitly notes that other calibration priors could change the result.

## Matched comparison on the same ACT data

Use the paper's five array bands, bin selection and linearized EB and TB model. Add one hypothetical, zero-mean Gaussian angle shared by all five array bands, with standard deviation shown below. All original independent errors stay in place; the new angle is not a substitute for them. To compare the axion shapes without guessing their high-multipole behavior, extract the center lines of the shaded axion bands in the vector PDF of Figure 7 and keep only bins wholly inside the shown multipole range (1,490 spectral measurements). We compare at fixed residual covariance evaluated at zero misalignment; uncertainty sensitivity of the full constant fit is separately checked with the paper's iterative angle-dependent covariance. The sign and scale of the figure extraction were checked against the independently binned constant-angle spectrum (correlation 0.99999999). The two fit implementations use normal equations versus a separately whitened augmented least-squares design.

Positive gaps disfavor the given mass versus the matched near-constant template; negative gaps favor it. “Spectra” excludes the angle penalty; “with penalty” includes it, but neither is a posterior probability or detection significance.

| Extra shared angle uncertainty | −27.82: spectra | −27.33: spectra | −27.82: with penalty | −27.33: with penalty |
|---|---:|---:|---:|---:|
| None | +5.38 | +5.54 | +9.48 | +8.72 |
| 0.05° | +1.80 | +2.12 | +6.12 | +5.94 |
| 0.08° | −0.09 | −0.01 | +3.59 | +3.59 |
| 0.10° | −0.74 | −0.84 | +2.36 | +2.35 |
| 0.15° | −1.34 | −1.72 | +0.53 | +0.38 |

Dropping the small amount of additional spectral data above multipole 3,000 gives the same qualitative pattern: at 0.08° the spectral gaps are only +0.08 and +0.16; at 0.10° they are −0.56 and −0.66. The nominal, no-shared-error result is close to the paper's full-range spectral comparison in both cuts.

The independent all-bin constant-angle fit returns about 0.204° ± 0.058°, matching the published baseline to displayed precision. In the fitted constant-angle model, an extra shared uncertainty of about 0.08° is enough to bring the fitted angle down to approximately two standard deviations from zero, and 0.10° brings it to about 1.7. This tests a common error specifically, not independent errors for every detector or correlations within only one array.

**Scope:** We do not estimate the actual common error. This is an ACT-only audit of five plotted mass examples, not a new scan, a joint ACT–Planck fit, a dust or leakage analysis, or a recalculation of the Bayesian mass credible intervals. The external optics covariance, full numerical templates, and amplitude prior still matter. The relevant next check is an independently calibrated absolute angle or independent polarization measurements that constrain the same nonconstant shape.

## Replay

Run `bash fetch.sh`, then `python extract.py`, `python fit.py`, and `python verify.py` in this directory. Python packages: NumPy, SciPy, Astropy and PyMuPDF. The download is about 420 MB; the full FITS expands to about 900 MB. The script verifies source file hashes; no institutional data access is required.

Sources: [Adak et al., ACT axion mass scan and Figure 7](https://arxiv.org/pdf/2611.37678v1); [Diego-Palazuelos & Komatsu, constant-rotation analysis](https://arxiv.org/abs/2509.13654); [their pinned spectrum-ordering implementation](https://github.com/pdp79/act_dr6_analysis/tree/fccbe165e60a37ff436275180f7f046985515d42); [official ACT DR6 release](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_pspipe_spectra_cov_info.html).
