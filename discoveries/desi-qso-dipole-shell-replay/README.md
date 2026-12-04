# A DESI quasar velocity fit depends on how the redshift shells are assigned

**Reproducibility note.** Using the public DESI DR1 files and exactly the reported **856,831 quasars**, we do not reproduce the reported **358 km/s** result with the printed estimator when the 390 shells are assigned by observed redshift and held fixed. The best fit is **1.33 km/s** with equal-width shells. A known velocity injected into the very same catalog is recovered if its pre-shift shell labels are retained, but almost disappears when the shells are assigned from the shifted redshifts. Neither result is a new measurement of our actual motion.

## Source and filter

[Wu and Xia, Phys. Rev. D 114, 043544](https://doi.org/10.1103/kgvk-d4dw) give the headline velocity. We implemented Eqs. 1, 5, 8 and 9 as printed in [their public manuscript, §III.2](https://arxiv.org/html/2608.30914v1), including its different uses of weights in the monopole and objective. We used the [DESI DR1 v1.5 clustering catalogs](https://data.desi.lbl.gov/doc/releases/dr1/#large-scale-structure-catalogs) from both caps, with the same published redshift range, 0.8 < z < 2.1. That gives 555,913 northern and 300,918 southern quasars, exactly matching the combined sample size in Table 1. The manuscript names the number of shells but does not specify a reproducible rule for assigning data to them.

## Same catalog, same written objective

Speeds below are minimizers of the written objective with fixed shell membership. The last column evaluates the objective at the publication's reported quasar vector, not just at its speed.

| Rule for 390 observed-redshift shells | Fit speed (km/s) | Objective at published vector / at our minimum |
| --- | ---: | ---: |
| Equal width in z | 1.327 | 3.782 |
| Equal width in log(1+z) | 0.255 | 3.605 |
| Equal object count | 0.498 | 3.761 |

These results used the catalog weights; recomputing the weights from the catalog components and using unit weights gave the same qualitative result. We checked both the closed first-order normal equations and a direct numerical minimization of the written objective. Taking the other natural interpretation, reassigning shells from trial-deboosted redshifts, produces a different objective. At the published vector it was 1.004 times its zero-vector value for equal-width shells and 1.011 for quantile shells, so zero already scored better in these two implementations. We did not characterize all its local minima or unreported shell rules.

## What happens to a known injected velocity?

We Doppler-shifted the observed redshifts by 370 km/s in each of four directions. For each injection, both comparison fits retain exactly the same quasars within the shifted outer redshift cuts, and we subtract the corresponding unshifted fit.

- Preserving the original, pre-injection shell labels recovers **369.94 to 370.04 km/s**.
- Reassigning the shells by the shifted redshifts recovers a vector change of only **0.66 to 2.90 km/s**.
- In a separate control, define fixed shell labels by first deboosting the **unchanged** catalog with a 370 km/s seed. Fitting those held labels recovers about **370 km/s in the seed direction**, for each of four different seeds. This is a diagnostic of label dependence, not evidence that the authors used any particular seed.

The distinction is physical: a Doppler shift moves quasars between redshift bins as well as within them. Sorting afterward can discard the very movement a within-bin estimator is trying to measure. A mock test with pre-shift labels can pass even when the same estimator with post-shift labels loses its response. The paper's exact shell assignment and any sensitivity correction would be needed to distinguish these cases.

## Replay

Install NumPy, SciPy and Astropy. Download the two original FITS files alongside the script:

- [North, official European DESI mirror](https://webdav-hdfs.pic.es/data/public/DESI/DR1/survey/catalogs/dr1/LSS/iron/LSScats/v1.5/QSO_NGC_clustering.dat.fits)
- [South, official DESI archive](https://data.desi.lbl.gov/public/dr1/survey/catalogs/dr1/LSS/iron/LSScats/v1.5/QSO_SGC_clustering.dat.fits)

Run `OPENBLAS_NUM_THREADS=1 python3 replay.py`. The script verifies both SHA-256 values and the sample count. Independent and not peer reviewed. This is a check of a published estimator, not a measurement of the CMB dipole, a finding of zero motion, or a resolution of the cosmic dipole tension.
