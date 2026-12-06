# A coordinate check for the early Jurassic polar-wander signal

**The released spherical-harmonic helper swaps longitude and colatitude.** On the released flooding maps, correcting that swap changes the interpretation of a targeted robustness test for 200–190 million years ago. A separate logistic fit does not use the affected helper and still finds a quadrupolar pattern on the full sample. Neither result establishes whether Earth's solid exterior actually shifted in this interval.

## What we checked

[Domeier et al., *Science* (2026)](https://doi.org/10.1126/science.aec8423) used ancient flooding maps to look for the sea-level signature of Earth's solid exterior rotating relative to its spin axis. One alternative is that smaller regional patterns look like a global pattern when only certain regions are observed.

In the authors' [Zenodo v2 archive](https://doi.org/10.5281/zenodo.21482018), `methods.py::sh_design_matrix` passes `rlons, rcolats` to `sph_harm_y`. The [SciPy API](https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.sph_harm_y.html) requires polar angle (colatitude) first. For degree 2, order ±1, the corrected columns match the closed-form Cartesian harmonics to 2.3e-16 on the tested maps; the released columns differ by up to 0.84. An independent associated-Legendre evaluation matches the corrected higher-degree basis, and a direct ridge solve matches the optimized readout.

## What changes

We used the archive's default high-degree null spectrum and ridge/taper settings for a targeted replay: synthetic fields have no original degree-2, order ±1 power, are sampled where flooding changed, reduced to signs, and fit on those same sample points. For the early Jurassic interval:

| Analysis | Released coordinate order: null draws ≥ observed | Correct coordinate order |
| --- | ---: | ---: |
| Maximum degree 30 | 0/1,024 | 168/1,024 |
| Maximum degree 45 | 0/1,024 | 98/1,024 |
| Maximum degree 55 | 0/1,024 | 79/1,024 |
| Degree 45, excluding mapped active foreland and incipient margin cells | 0/1,024 | 74/1,024 |

At maximum degree 45, corrected observed power is 0.07831 and the corrected null's 95th percentile is 0.09781. In an exploratory 256-draw comparison, each of the other three highlighted intervals still exceeded its corrected 95th percentile at degree 45. For the 100–90 Ma interval, corrected exceedances were 7/256, versus 1/256 using the released order.

The unaffected early Jurassic logistic fit gives a 111° axis on the one-degree grid and a likelihood-ratio statistic of 144.350. A separate replay of the repository's 2° cluster-sign null with 4,096 draws gives a Monte Carlo tail estimate of 0.044 unfiltered (0.032 with the tectonic mask). But when fitting on five longitude bands and scoring the sixth, the quadrupole has worse total held-out log likelihood than an intercept-only model in both tested band alignments. These are distinct checks with different nulls; the logistic fit's in-sample evidence remains. Longitude holdouts are a coarse geographic sensitivity test, not independent continents or a replacement for geological validation.

## Limits and replay

This is an independent, AI-assisted computational audit of public code and data, not peer reviewed. The archive README lists an aliasing notebook that is absent from the v2 ZIP. We used the released helper and declared a degree sweep rather than asserting that these settings or this helper version generated any particular figure in the paper. The synthetic null does not model every regional geological process. These results make the early Jurassic aliasing check less convincing, not the entire paper wrong or the event impossible.

Download the CC BY 4.0 [author archive](https://zenodo.org/records/21482018/files/TPW_inversion_v.2.zip) into this directory and confirm MD5 `a909fa12bf559d2f20c06a8711fe237a`. Unzip it, leaving the author files in `TPW_inversion-master/`. With Python, NumPy, pandas, SciPy ≥1.15 and scikit-learn, run:

```sh
OPENBLAS_NUM_THREADS=4 python alias-audit.py
OPENBLAS_NUM_THREADS=4 python replay.py
OPENBLAS_NUM_THREADS=4 python cluster-long.py
```

The author data and code are credited above and are not bundled here. The scripts read only geometry and statistical helper functions from the pinned local archive. Output files record the principal runs.
