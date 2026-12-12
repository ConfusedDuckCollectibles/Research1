# Two different projected slopes for the same strong-lensing perturber

[Wu et al. v1](https://arxiv.org/abs/2612.16183v1) compare dark-halo models with two unusually dense lensing perturbers. For **B1938+666 A**, the top panel of Figure 3 places a **locally evaluated slope** prediction against an observation reported as an **interior mass-weighted slope**. They are different measurements, even at the same nominal radius. This check identifies the difference in the public figure. It does not identify which function was used in the unreleased numerical likelihood or decide whether small-scale primordial power is enhanced.

## What differs

Let Σ(R) be projected surface density at radius R and M(R) the projected mass inside that radius. In the signed convention used by Wu et al., the two slopes are
```
local:            d ln Σ(R) / d ln R
interior average: d ln M(R) / d ln R − 2 = 2πR²Σ(R)/M(R) − 2
```
The second is the negative of the mass-weighted slope defined by [Tajalli et al., eqs. 8–9, section 4.3](https://arxiv.org/abs/2505.07944). Tajalli’s Table 2 row for free-concentration NFW gives positive 0.85 at the robust radius; Wu’s Table I uses the signed value −0.85. The sign flip is correct. It does not convert an interior mean into a local derivative. The two definitions agree for a pure power-law surface density but not for a curved NFW profile.

## Independent checks

- **The observed point:** At Wu’s central converted mass and concentration (log₁₀ M₂₀₀c = 8.68 and log₁₀ c₂₀₀c = 2.17), the same spherical NFW profile at 91 pc gives a projected log mass of 7.49, an interior slope of **−0.87**, and a local slope of **−1.14**. The displayed observation is log mass 7.48 and slope **−0.85**. These are transformations of central inputs, not an inference from an unpublished joint posterior. The difference between definitions for that particular profile is 0.27, in excess of either displayed one-sided slope error (0.14 and 0.18).
- **The prediction in the figure:** Extract the standard power-law cosmology's concentration curve from Wu’s released Figure 4 panel. Independently project it with each NFW slope formula and compare against the orange solid trace in Figure 3 over the common plotted mass range. The trace agrees with the **local** derivative to **0.0026** RMS in slope, versus **0.0228** RMS for the interior slope. At projected log mass 7.0 the plot gives −0.254, the local calculation −0.257, and the interior calculation −0.228.
- **Independent projection:** Direct integration of the spherical density, the cylinder's included shell fractions, and the derivative of the line-of-sight integral gives the same two slope formulae. This checks the distinction without relying on derivatives of the plotted trace.

A conditional sensitivity run with the released concentration traces, 0.23 dex concentration scatter, the printed Gaussian errors and a common toy mass distribution gives a **larger** blue-tilt versus standard-power-law preference for A when its slope definitions are matched. For the two illustrated tilts (kₚ = 5; mₛ = 1.8 and 2.3), its changes in log score go from +2.33/+2.63 to +3.18/+3.90. That is an illustration of direction, **not** a revised inference: it uses a toy log-mass slope, no lens-detection selection, no observational covariance, and not the authors' mass-function implementation. It does not recalibrate Figure 2 contours or reject the blue-tilt explanation. The code DOI [listed by the study](https://doi.org/10.5281/zenodo.22986002) was access restricted when checked, so the unpublished computation could already handle the conventions separately.

## Reproduce

Python 3 with NumPy, SciPy and Pillow. From the [arXiv v1 source bundle](https://arxiv.org/src/2612.16183v1), extract only `cm_B1938_A.png`, `cm_J0946_H_z0.222.png` and `m2d_gamma_B1938_A.png` into the working directory. No publisher images are redistributed here. Then run:

```sh
python conventions.py
python quadrature.py
python digitgrid.py
python digitweight.py
python digitmatched.py
```

The input PNGs can be checked against `inputs.sha256`. The projection uses the WMAP-7 parameters described in the [simulation paper](https://arxiv.org/abs/2412.16072). The image extraction is limited by pixel resolution and works on the v1 figures. This is an AI-assisted audit, not externally peer reviewed.
