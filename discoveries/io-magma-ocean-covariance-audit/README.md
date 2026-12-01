# An archived covariance mismatch in the Io magma-ocean calculation

The research code released with Park et al.’s [Nature study of Io’s tidal response](https://doi.org/10.1038/s41586-024-08442-5) effectively drops three correlations that the paper says to include. This is visible in the code **and in the scores stored in both public sampling runs**. Restoring the correlations changes the archived depth estimate by only a few kilometers in this check. It does not overturn the paper’s conclusion about a shallow, thick, global magma ocean in the models tested.

## The mismatch

The Methods and Extended Data Table 1 specify a Gaussian likelihood over two gravity coefficients and the real and imaginary parts of the tidal Love number. A pair's covariance is its correlation times the two relevant standard deviations. At lines 171–173, both `GI_Io.py` and `GI_Io_no_magma.py` multiply all three correlations by the same product of the **squared** gravity uncertainties. In the released configuration the intended correlation between C₂₂ and Re(k₂) is about 0.522 (0.5120 in the paper). The implemented correlation is about 7.5×10⁻¹⁸. We checked that the sampler uses those entries; its score is not subsequently replaced with the tabulated covariance.

The original-code calculation reconstructs the stored log scores in **all 7 million tested draws**, every tenth iteration for all 700 walkers in both 50,000-step chains, to maximum absolute error 5.4×10⁻¹⁵. Direct inverse multiplication and a Cholesky solve agree to 2.2×10⁻¹⁴ on checked squared residuals. An independent conditional-normal calculation below uses all the ocean samples after the archive notebook’s 500-iteration discard. Neither replayer executes the authors’ source.

## How much does it matter in this archive?

| Ocean depth measure | As archived | Correlations restored |
|---|---:|---:|
| 0.135th percentile | 318.33 km | 314.89 km |
| Median | 642.29 km | 638.88 km |
| Central 90% | 442.15–848.08 km | 439.04–844.79 km |
| Fraction of the conditional distribution ≤318 km | 0.1328% | 0.1539% |

These estimates use all **34.65 million** stored ocean draws after discarding 500 iterations, as the archive notebook specifies. Restoring the archive's configured correlations moves the low-tail estimate down **3.44 km**. Using the paper's rounded correlations instead gives 314.99 km. Discarding 10,000 iterations instead gives 319.13 → 315.44 km. Four separate 10,000-step windows all give a smaller tail estimate after restoration, with shifts of roughly 1.5–6.8 km. A 1,000-step block resampling diagnostic on the thinned late sample put the paired shift at about −6 to −1 km; it checks sampling variability within this trace, not model uncertainty.

The separate surface-libration forecasts were also little changed: the median rose from 272.20 to 272.41 m with an ocean and fell from 257.80 to 257.69 m without one (late samples). Overlap of the two normalized one-meter histograms moved from 39.84% to 39.51%, a descriptive check at one bin width, not an instrument forecast.

The paper itself gives a 605 km median and 420–810 km central 90% interval. The archived notebook’s bundled corner plot instead labels the median 642.3 km, consistent with replaying the listed v4 chain. We cannot tell which exact samples or plotting inputs produced the article's different central summaries. The difference predates our reweighting. We therefore report a sensitivity check on the **released archive**, not substitute numbers for the paper.

This is a likelihood-ratio reweighting, not a fresh Markov chain or a new fit to spacecraft data. It changes only the three correlations, holds the original priors and model family fixed, and preserves the paper’s choice to leave Im(k₂) uncorrelated. It cannot test other magma geometries, thinner oceans outside the prior, or make a model-selection claim. The 0.135th percentile is a conditional model-tail estimate, not a physical depth barrier. Draw rows are correlated; the reported weight-only effective counts are not independent posterior sample counts.

## Replay

Use Python 3.11+ with NumPy and h5py. Get `CPCG.zip` from [Ermakov and Akiba, Zenodo v1](https://doi.org/10.5281/zenodo.14029354), MD5 `396320c863e4566f93e9eb62886b9389`. From a directory with at least 9 GB free **after** saving the archive, run:

```sh
bash replay_archive.sh /path/to/CPCG.zip
```

The script checks the archive checksum, reads one HDF5 member at a time, checks both stored likelihoods, and produces the diagnostics in [expected-results.json](expected-results.json). For the exact source locations, see the two drivers, `mcmc.py`, and cells 3, 5 and 11 of `JupyterNotebooks/IoMCMC.ipynb` (zero-based). The analysis is AI-assisted and not peer reviewed. No author data files, figures, or code are redistributed.
