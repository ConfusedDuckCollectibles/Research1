# EPIC 212700926: one short timing record, two resonant orbits

**A large tadpole and a horseshoe both reproduce the published discovery timing at its reported precision.** The two orbits are very different: the tadpole swings around one triangular region and stays on one side of opposition, while the horseshoe spans both sides. This is an independent numerical scope check, not evidence that either planet exists.

[Del Ser et al. (MNRAS, DOI 10.1093/mnras/stag2346)](https://doi.org/10.1093/mnras/stag2346) reported two transit-like signals near a 9.49-day period, separate fits differing by about seven minutes, and near-opposition geometry. The authors already call the system a candidate and say the short K2 baseline resolves no dynamical transit-timing variation. The question here is narrower: **does that timing record distinguish horseshoe motion from large tadpole motion, assuming both signals are planets around the same star?**

## What we checked

- **Circular separatrix.** In the leading circular averaged equation of [Leleu, Robutel & Correia](https://arxiv.org/abs/1510.09165), the energy is `z_dot²/2 + 3 μ n² [−cos(z) + (2−2 cos(z))^(−1/2)]`. The saddle at 180° has energy `4.5 μ n²`. With the paper's nominal mass sum and 174.96° timing phase treated as a circular resonant angle, crossing the saddle requires an instantaneous period difference equivalent to about **18.05 minutes**, versus **6.91 minutes** from the two fitted periods. Direct circular three-body integrations at this initial phase also stay on one side. This is an illustrative circular initialization, not an inference that a fitted transit period equals the instantaneous osculating period, nor that the paper's circular map was labeled incorrectly.
- **Two fits to the discovery timing.** We read the centers and vertical error bars from the authors' vector Figure 13, using the printed axis ticks, rather than obtaining private timing data. The extracted residual RMS values (1.306 and 2.409 min) reproduce the paper's rounded values (1.31 and 2.41 min). We fit each planar Newtonian model to all 14 plotted transit times, allowing two initial periods and two initial longitudes to vary. Total mass and mass ratio use the paper's nominal values. For these examples both bodies have a fixed initial eccentricity `e`, and their apsides point in opposite transverse directions. A separate barycentric integration tracks their osculating **mean** longitudes, rather than classifying the orbit from its instantaneous true angles.

| Example | Initial eccentricity of each body | Descriptive timing χ², 14 points / 4 fitted values | Mean-longitude separation, next 3,000 days |
|---|---:|---:|---|
| Circular | 0 | 24.05 | 24.0°–174.7°, no crossing |
| Large tadpole | 0.018 | 11.82 | 24.3°–179.5°, no crossing |
| Horseshoe | 0.024 | 8.98 | 24.6°–335.4°, crosses opposition and spans both triangular regions |
| Two independent linear ephemerides | — | 8.84 | Not a dynamical model |

The score uses the mean of each marker's two plotted one-sigma errors; it does not assume the full timing covariance is known or turn differences into odds. Replacing exact edge-on conjunctions with projected minima at a common inclination of 87.53° changed the tadpole/horseshoe scores to 11.81/8.97. These are examples, not a marginal likelihood, orbital stability claim beyond the integration, or a refit of the raw photometry. The fitted horseshoe scores better than this tadpole example, but the short timing series does not rule the tadpole out on its own. An unequal or uncertain mass, other eccentricity vectors, unknown correlations, and uncertainties from the original photometric processing were not marginalized over.

A longer sequence of transit centers that resolves the relative phase evolution, rather than only a small difference in two local periods, can distinguish these dynamical explanations. Other astrophysical interpretations require separate tests.

## Replay

With Python 3, NumPy and SciPy, run `bash check.sh`. It downloads and checks the SHA-256 of the public [Figure 13 SVG](https://arxiv.org/html/2612.13025v1/EPIC212700926_v416_pair1_TLSi01_TLSi02_observed_ttvfast_oc_paper_version2.svg) from the [versioned paper](https://arxiv.org/html/2612.13025v1#S7.F13). The papers and figure are not copied into this repository. Network access is used only for that download; set a local `fig13.svg` with the expected checksum to run offline. The main timing integrator uses star-relative equations and DOP853, and the classification cross-check independently sums barycentric pairwise forces with RK45. Small floating-point differences across platforms are expected.

Independent AI-assisted research note; not externally peer reviewed.
