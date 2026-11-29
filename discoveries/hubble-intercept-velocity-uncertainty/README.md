# How galaxy-motion uncertainty changes a local Hubble-diagram test

**A reanalysis of one internal distance-ladder check, not a measurement of the Hubble constant.**

Nearby galaxies move under the gravity of their neighbors as well as with cosmic expansion. A common velocity error affects every supernova in the same galaxy. In one recent preprint, applying a best estimate of those motions still left a reported 3.9-standard-deviation mismatch in a particular nearby-versus-distant supernova comparison. We reproduce roughly that number if the motion corrections are treated as exact. Giving the nearby galaxies the residual velocity scatter cited by that same paper brings the comparison to **1.14 standard errors**, without dropping any of the 35 matched nearby hosts and without applying an average distance-selection correction.

| Same 35 nearby hosts and same Hubble-flow sample | Nearby–flow intercept difference | Standard error | Difference / error |
| --- | ---: | ---: | ---: |
| Fixed Manticore-Local velocities; native covariance | 0.12060 mag | 0.03114 mag | 3.87 |
| Add shared residual uncertainty of 145.2 km/s per host | 0.05807 mag | 0.04389 mag | 1.32 |
| Add shared residual uncertainty of 172.5 km/s per host | 0.05416 mag | 0.04740 mag | 1.14 |
| Add shared residual uncertainty of 199.8 km/s per host | 0.05073 mag | 0.05106 mag | 0.99 |

Both the estimate and its error change: the same speed error translates into much more distance uncertainty for the closest galaxies, so they get less weight. As a check on the input conventions, the released covariance diagonal for SN 2011fe is about 0.032 square magnitudes, whereas the release's separately reported nominal peculiar-velocity magnitude error squared is about 2.24 square magnitudes. The full covariance diagonal is smaller than that separately reported velocity term for 61 of our 73 nearby light curves. This is consistent with the native Pantheon+ calibrator analysis using measured Cepheid distances rather than inferring their distances from their redshifts. The native covariance is retained here; the added term models uncertainty for the *different*, redshift-based use.

## What was tested

- Target: [Dong et al., arXiv:2610.31181v2](https://arxiv.org/abs/2610.31181v2), Eqs. 1, 5, 7, 8 and 20. The authors already flag uncertainties in the velocity estimates and give a separate three-host deletion analysis that yields about 1.7 standard deviations. The result here is an all-host covariance sensitivity test, **not** that deletion analysis.
- Cohort: 73 Pantheon+ light curves in the 35 external-velocity host matches, representing 40 distinct physical SNe after merging the 2005df alternate light curve. 277 light curves in the released SH0ES Hubble-flow selection. Match the first 42 SN names in the pinned [Local Distance Network crosswalk](https://github.com/StefCas789/H0DN/blob/cc0a4b9f36e65470d514f254a3c5cffa463fbd94/data/sn1a_calib.dat), recognizing the exact release aliases `2005df_ANU` and `2008fv_comb`. Separate intercept fits with fixed Ωm=0.3153 reproduce the corrected magnitudes (23.93224 nearby, 23.80577 flow, rounded) and the paper's preliminary volume-bias calculation to about 0.001 mag. The headline table uses a two-intercept joint fit with the original full cross-sample covariance, so its point estimates need not exactly equal the separate fits or the original sequential posteriors.
- Sensitivity: a residual speed perturbation E_h for host h is shared over all its light curves. The first-order magnitude response is approximately 5 E_h / (ln(10) c z_HD). Add its outer product for each host to the corresponding nearby block and refit both intercepts. Independent host residuals follow the Gaussian stochastic component used as a model in [Stiskalek et al., Appendix D](https://arxiv.org/html/2509.09665v3#A4); 172.5 ± 27.3 km/s are the published residual-scatter inputs, not the errors on the individual reconstruction estimates. The model intentionally does not add an assumed covariance of reconstruction modes or fit a selection function.
- Checks: a second implementation reads the source data separately and uses Simpson integration plus direct linear elimination, instead of adaptive quadrature and a whitened QR fit. It reproduces 3.87298 and 1.14259. Keeping one light curve per physical SN gives 1.33 at the same scatter. Two alternate flow cuts give 1.12–1.19. An alternate Carrick redshift correction with its published 216.6 km/s scatter gives 0.68. A nonlinear redshift-to-magnitude moment propagation at 172.5 km/s gives 1.26 under a flat positive-distance prior and 0.69 under a simple uniform-in-volume prior; these are illustrative, not substitutes for a joint likelihood.

**Limits.** These are sensitivity ratios for a specific internal SN intercept comparison, not a new estimate of the original paper's exact Bayesian significance. The tabulated model velocities were themselves obtained in a fit using these Cepheid hosts and a specified selection model; they are not independent measurements of host motion. A full reanalysis would model that dependence, spatial correlations and selection jointly. Neither result explains or resolves the broader early-versus-late Hubble tension; the standard Cepheid–SN calibration does not use these very low-redshift host redshifts to measure their distances. Methods and code were developed with AI assistance; this note has not been externally peer reviewed.

## Reproduce

Work in a scratch copy of this folder. Only the scripts and this note are redistributed; the data download script fetches original releases.

```bash
bash fetch-inputs.sh
node replay.cjs
# For the expanded checks (Python 3 with numpy, scipy, pandas and lxml):
OPENBLAS_NUM_THREADS=1 python audit.py > audit.log
```
