# Can one XRISM observation distinguish a dark-matter line from foreground gas?

[Yin et al.](https://arxiv.org/html/2612.00367v1#S5) estimate that one million seconds of XRISM Resolve exposure on the Milky Way's Limiting Window could test a dark-matter line near 3.516 keV. Their fiducial projection is 4.5–5.0 sigma under background/statistical assumptions; they note that nearby potassium and chlorine lines would need to be modeled. This synthetic design check estimates the statistical cost of allowing those foregrounds to vary. It does not process observed spectra or give a new dark-matter limit.

A model calibrated to an illustrative **4.75** continuum-only expected likelihood-ratio significance gives:

| Scenario | Expected local statistic, 1 million seconds | Exposure for statistic 5 |
| --- | ---: | ---: |
| Foregrounds free, centroids fixed; 150 km/s gas, potassium equivalent width 1 eV | 4.57 | 1.20 million seconds |
| Same gas, with ±1 eV common foreground-template shift also fitted | 4.22 | 1.41 million seconds |
| Broad gas (300 km/s), potassium equivalent width 3 eV, with shift fitted | 3.50 | 2.05 million seconds |
| Broad gas plus its lines 1 eV closer to the candidate, with shift fitted | 2.97 | 2.83 million seconds |
| 150 km/s gas and weaker halo column (0.64 of the baseline), with shift fitted | 2.88 | 3.02 million seconds |

The broader, shifted case is a stress test assembled from the preprint's model-variation scales, not a measurement of the Window. If the foreground centroids can be constrained independently, considerably less exposure is lost in this model. For observation design, a useful missing input is a constraint on the local foreground widths and centroids, not just a deeper measurement of the continuum.

## What was computed?

- Use a Gaussian instrumental core with 4.5 eV full width at half maximum. The mock signal is at 3516 eV; its additional velocity dispersion is 70 km/s. Model potassium components at 3472.3, 3493.0, 3496.5 and 3510.5 eV, and chlorine at 3507.7 and 3508.8 eV with the paper's 1:2 doublet ratio. Use the same gas velocity width for all atomic lines in a scenario. The 3472.3 eV component is outside the fitting window and enters only via its tail.
- Set an illustrative flat continuum of 1.7 counts/eV per million seconds, with a constant and slope free in the null fit. Calibrate the extra line to 4.75 using that model without any atomic lines; this gives 22.48 signal counts per million seconds. This calibrates an example, not the authors' response or complete forecast.
- Inject the potassium resonance equivalent width indicated in each scenario, chlorine at one third and the other potassium components at one fifth each. These ratios (apart from the ratio inside the chlorine doublet) are scenarios, not inferred measurements. Profile all five foreground amplitudes independently and nonnegatively; optionally profile a common shift of the **foreground relative to the signal template** over ±1 eV. This is a reduced nuisance model, not a model in which an instrument-wide calibration shift moves only the atoms. Such a relative offset could also arise from gas motion or line modeling.
- Expected counts under signal plus background populate the mock spectrum. The statistic is the square root of twice the expected Poisson log-likelihood difference from its best signal-free fit (an Asimov calculation). Values are local to one specified energy, not corrected for searching over energies. At fixed model parameters the statistic grows as the square root of exposure. No independent prior on the foreground shift is included.
- The continuum-noise Gaussian overlap of only the signal and nearby potassium component is 0.252 in the 150 km/s case. The code separately computes the full local Poisson-weighted information after projecting out free fixed-centroid foreground amplitudes. A second implementation reproduces 4.57 and 4.22 with a different constrained optimizer and half-width bins.

Results depend on the instrument response, line strengths, gas model, halo column, background and observing conditions. There is no calibration floor, point-spread redistribution, background response, spectral covariance among pointings, or actual observed event list in this calculation. In particular, it is not evidence for a 3.516 keV signal or a replacement for the authors' published archive analysis. See their [line modeling](https://arxiv.org/html/2612.00367v1#A4) for actual data.

## Reproduce

With NumPy and SciPy installed, run `python3 replay.py` and `python3 independent.py`. Both replay outputs are included in [results.txt](results.txt).
