# The OGLE data do not yet identify the spin of dwarf-planet candidate 2026 ED138

**Finding.** The two reported brightness periods are separated by almost exactly one **sidereal** cycle per day. The time sampling makes their fitted light curves difficult to distinguish. A separate search over the public OGLE measurements looks significant if their quoted photometric errors are treated as the entire noise budget, but it does not clear a global 5% threshold when the noise scale is fitted or when night-level residuals are resampled. This supports the authors’ caution; it does not imply constant brightness or pick a rotation period.

Sources: [Mróz et al., Dec. 4 revision, §4](https://arxiv.org/html/2611.15959v2#S4); [OGLE astrometry and photometry, Zenodo 24144451 (CC BY 4.0)](https://doi.org/10.5281/zenodo.24144451); [NASA/JPL Horizons](https://ssd.jpl.nasa.gov/horizons/). The included ephemeris is the geocentric observer table (quantities 19, 20, 21 and 24) for Horizons solution JPL #2, record 50669763, at the OGLE timestamps. Keeping these values fixed avoids relying on future updates to the orbit service.

## The periods share the same observing-window feature

The frequencies for 1.18077 and 0.54066 days differ by **1.002686 cycles/day**. That is within **0.000052 cycles/day** of a sidereal cycle (Earth’s rotation relative to the stars), well below the inverse observed span of **0.000205 cycles/day**. The difference from one solar cycle is much larger. The weighted sampling-window amplitude at that separation is **0.867** on a scale from zero to one. After fitting out an intercept and phase slope, the two weighted sinusoid spaces still have correlations of **0.888** and **0.846** along their two most similar directions.

A joint fit to the 91 I-band and 11 V-band observations recovers the published absolute magnitudes within 0.001 mag and the phase slope within 0.001 mag/degree. With the reported candidate periods held fixed, the shorter alias fits better in **83 of 85** leave-one-night checks. This is a comparison conditional on those two choices, not a confirmation that either period is real. Subtracting the JPL down-leg light time scarcely changes the fixed-frequency comparison. Further observations spread across times of night or observing longitudes would help separate the aliases.

## The detection depends on the noise model

Use the 91 I-band points. At each trial frequency fit a sinusoid, an intercept, and a phase slope by weighted least squares. The no-sinusoid fit gives **χ² = 229.10 on 89 degrees of freedom** under the quoted errors. The grid spacing is one sixth of the inverse time span.

| Frequency range (cycles/day) | Strongest grid period (days) | Gaussian, quoted errors | Gaussian, fitted common noise scale | Residual sign flips by night |
|---|---:|---:|---:|---:|
| 0.2–4 | 0.252546 | 0.002 | 0.284 | 0.392 |
| 0.2–2 | 0.540662 | 0.002 | 0.492 | 0.626 |

These are global Monte Carlo p-values from 499 draws per null model, counting the strongest peak anywhere in the same grid, with a plus-one correction. For the common-scale test, normalize the peak improvement by the null residual sum of squares in each realization. The night sign-flip comparison preserves the observed within-night residual structure and uses one random sign per observing night; it is an approximate sensitivity check, not a test covering arbitrary long-term systematics. Extra scatter might include photometric effects, real nonperiodic variability, or other model error. The broader search’s peak and the narrow search’s alias are **not** new period measurements. No changes to the paper’s orbit, diameter or classification are inferred.

Run `OPENBLAS_NUM_THREADS=4 python3 audit.py` with Python and NumPy. The included `table1.txt` is the unchanged CC BY 4.0 OGLE table; `ephemeris.csv` contains the five fields used by the audit. See `results.txt` for output.
