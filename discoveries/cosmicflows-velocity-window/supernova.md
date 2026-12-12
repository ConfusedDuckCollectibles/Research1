# Do the plotted Cosmicflows profiles predict the supernova distances?

**The published central flow curves do not improve the tested supernova Hubble diagrams when forwarded as Doppler shifts.** Pantheon+ disfavors both fixed curves in this test; a separate DES-Dovekie sample disfavors the central Bézier curve more clearly than the Gaussian-process curve. This tests the specific curves, not every possible local-flow model, and does not decide whether dark energy evolves.

## What was tested

[Luongo and Muccino, v1](https://arxiv.org/abs/2612.15859v1) fit spherical radial flows and propose checking their reconstruction on Pantheon+ or DES supernovae. We test the central curves from their released figure files (not just their expansion-rate plot), using the public [Pantheon+ likelihood inputs](https://github.com/PantheonPlusSH0ES/DataRelease/tree/82af1443540fa9e046c317545c9b93cbbad573f8/Pantheon%2B_Data/4_DISTANCES_AND_COVAR) and [DES-Dovekie recalibration](https://doi.org/10.1093/mnras/stag632). Earlier work, including [Kenworthy, Scolnic and Riess](https://arxiv.org/abs/1901.08681), tested other local-void profiles with supernovae; the comparison here is specific to these two newly plotted curves.

With positive velocity directed away from the observer, solve
`1+z_CMB = (1+z_cos) sqrt[(1+v(z_cos)/c)/(1-v(z_cos)/c)]`.
Under a Doppler-only perturbation, the distance prediction is
`D_L = (1+z_hel)(1+z_CMB) χ(z_cos)/(1+z_cos)`,
where `χ` is the unperturbed flat ΛCDM comoving distance. This follows from reciprocity with background angular-diameter distance and the source/observer redshift factors ([Davis and Scrimgeour, section 4](https://arxiv.org/abs/1405.0105)). A free magnitude offset removes the absolute distance-ladder calibration. The velocity shape stays fixed while the flat ΛCDM matter fraction is profiled separately in each fit. For Pantheon+ we also profile a first-order sky dipole and use the released statistical-plus-systematic covariance. We use the CMB-frame redshift before the survey's standard peculiar-velocity correction; swapping in its nominal corrected redshift is a sensitivity check, not a change to the published SN likelihood.

| Hubble diagram and cuts | Rows | Added χ², plotted GP | Added χ², plotted Bézier |
|---|---:|---:|---:|
| Pantheon+, CMB-frame z > 0.05 | 1,052 | 57.29 | 75.17 |
| Pantheon+, CMB-frame z > 0.10 | 959 | 14.09 | 26.57 |
| DES-Dovekie, CMB-frame z > 0.10, DES discoveries only, Pantheon+ IDs removed | 1,471 | 1.72 | 11.32 |
| DES-Dovekie, same, z > 0.20 | 1,444 | 1.95 | 11.56 |

The upper redshift cut in Pantheon+ is 2.26; Cepheid calibrator rows are excluded. DES uses a free magnitude offset and matter fraction, no dipole; its published precision matrix is inverted **before** subsetting. All 1,820 DES-Dovekie Hubble-diagram rows match the metadata on four fields, allowing use of the actual CMB-frame redshift. Removing matching Pantheon+ candidate identifiers is not a guarantee of statistical independence (e.g., common calibration or alternate identifiers). Likewise, lower-redshift Pantheon+ objects can overlap the broad distance-ladder or velocity inputs. The cuts and fits overlap and are not combined as independent trials.

At z > 0.10, changing the flow amplitude rather than fixing it at one gives best fits of about **0.06 and 0.11** in Pantheon+, or **0.33 and 0.10** in DES-Dovekie (GP/Bézier; zero means no extra flow). None of these fit improvements over zero is larger than 0.50 in χ². This is a comparison of specified mean curves on public distance data, not a significance claim about all flow realizations. The published pointwise shaded bands are not a joint profile posterior. We do not include gravitational redshift, null-geodesic propagation, potential evolution, lensing, redshift-dependent recalibration of the light curves, or a refit of the velocity field; the transfer test does not exclude models with those effects.

## Separate geometric check on the BAO proxy

For a radial flow at a fixed epoch, the radial expansion perturbation is `(∂v/∂r)/a`, whereas the volume perturbation is `(∂v/∂r + 2v/r)/(3a)`. Thus the two agree only where the local derivative matches `v/r`. At z ≈ 0.706 the plotted Bézier curve implies a positive volume expansion residual of about +0.36 km/s/Mpc in the paper's normalization but a negative radial residual of about −1.96 in that same normalization at fixed epoch. Passing a 147.09 Mpc radial ruler through the simple Doppler redshift map gives a roughly **−2.9%** change in its redshift span at that observed redshift, versus **+0.5%** from the volume expansion proxy. This is a kinematic comparison, not a forward model of the DESI survey's clustering estimator, reconstruction, or selection. It is a distinct issue from the shell/sphere measurement-window comparison in the main note.

## Reproduce

Python 3 with NumPy, SciPy, pandas and PyMuPDF. Files are fetched directly; no source figures or catalogs are redistributed. Two routes evaluate the Pantheon+ transfer: integrate the density profile implied by the expansion panel and interpolate the inverse Doppler map; or extract the separate velocity panel and use iterative root solving with independent distance quadrature and nonlinear matter-fraction profiling. Their fixed-curve penalties at z > 0.10 agree to within 0.2 in χ². Differences at the lowest cuts reflect nonlinear nuisance profiling (the first route is linear in matter fraction).

```sh
curl -fL https://arxiv.org/src/2612.15859v1 -o paper.tgz
tar -xzf paper.tgz GP_tot.pdf Bezier_tot.pdf
p=https://raw.githubusercontent.com/PantheonPlusSH0ES/DataRelease/82af1443540fa9e046c317545c9b93cbbad573f8/Pantheon%2B_Data/4_DISTANCES_AND_COVAR
curl -fL "$p/Pantheon%2BSH0ES.dat" -o pantheon.dat
curl -fL "$p/Pantheon%2BSH0ES_STAT%2BSYS.cov" -o pantheon.cov
d=https://raw.githubusercontent.com/des-science/DES-SN5YR/c9a4fcafc4cbd19bd750dee47fc76194a45c181f/4_DISTANCES_COVMAT
curl -fL "$d/DES-Dovekie_HD.csv" -o des-DES-Dovekie_HD.csv
curl -fL "$d/DES-Dovekie_Metadata.csv" -o des-meta.csv
curl -fL "$d/STAT+SYS.npz" -o des-STAT+SYS.npz
OPENBLAS_NUM_THREADS=1 python sn_density.py
OPENBLAS_NUM_THREADS=1 python sn_velocity.py
OPENBLAS_NUM_THREADS=1 python sn_des.py
```

Research1 follow-up developed with AI assistance. Numerically checked; not externally peer reviewed.
