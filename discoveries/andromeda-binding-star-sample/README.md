# Andromeda’s binding-mass estimate changes with the Gaia star sample

The December 2026 [Local Group dynamics preprint](https://arxiv.org/abs/2612.07969v1) finds that the Milky Way and Andromeda would need an unusually high combined mass to be gravitationally bound if the *full-sample* Gaia DR4 proper motion is correct. The same [Gaia performance paper, §4.3](https://arxiv.org/html/2612.04025v1#S4.SS3) also reports separate estimates from blue and red stars. We propagated those published alternatives through the same velocity and mass equations. They do not give the same dynamical conclusion.

Using the central proper motions, a distance of 785 kpc and the weighted Milky Way halo correction:

| Gaia DR4 sample | Transverse speed (km/s) | Newtonian binding threshold | Binding threshold including a constant Λ | Classical Kepler timing mass |
| --- | ---: | ---: | ---: | ---: |
| Full | 211 | 5.29 | 9.31 | 11.48 |
| Blue | 42 | 1.34 | 3.68 | 4.85 |
| Red | 153 | 3.34 | 6.57 | 8.30 |

Masses are in trillions of solar masses. The reported full-sample median after propagating errors, 5.88, is higher than its central-input value. Our same-style propagation approximately reproduces it: 5.88, central 68% interval 4.75–8.21, versus 5.88 and 4.75–8.14 in the preprint. The corresponding illustrative Newtonian medians for blue and red are 1.91 and 3.48; their broad 68% intervals are 1.31–4.92 and 1.93–4.93. Blue and red only have reported statistical errors here. The small remaining full-sample differences are not evidence of an error: the replay uses a rounded reflex vector and independent component widths instead of the authors' full weighted covariance and draws. The blue and red samples overlap the full one and are **not** independent estimates or alternative posterior models to average equally.

A separate geometric check holds the other inputs fixed. To reach the Newtonian threshold for a combined mass of three trillion solar masses, the full-sample halo-frame motion would need to move by at least 18.97 microarcseconds per year. The full-to-blue shift is 45.54 microarcseconds per year and passes that threshold in the actual measured direction. This is a comparison of measurement/model choices, not a suggestion to select the blue stars as a correction.

## What does “bound” mean here?

The Newtonian column is the preprint’s point-mass energy condition. The Λ column instead holds angular momentum and mass constant in an isolated two-body model with fixed accelerating background. Its radial potential is `h²/(2r²) − GM/r − A r²/2` with `A = ΩΛ H0²`, `ΩΛ = 0.69`, and `H0 = 68.1 km/s/Mpc`. The inner orbit must lie below the outer potential maximum. At the boundary radius `s`, substitute `GM = h²/s + A s³` and solve equality of today's orbital energy with the potential at `s`. This isolates a model choice rather than modifying the classical timing argument. With Λ included, even the blue central estimate requires more than three trillion solar masses in this model.

No calculation here determines the actual Local Group mass, establishes which stellar sample best measures Andromeda’s center-of-mass motion, or predicts whether the galaxies merge. The calculations omit interactions with the Magellanic Clouds and M33 beyond the adopted static halo-reflex velocity, time-varying halo masses, friction, and other environmental forces. The Gaia team explicitly cautions that the inferred motions vary with stellar population and residual systematics. The observed discrepancy is in the inputs, not a mistake in the preprint’s full-sample arithmetic.

## Reproduce

Run `python3 replay.py` with NumPy and SciPy. The code compares the Λ saddle against separate direct potential calculations above and below each central threshold and checks the Kepler timing solution by radial quadrature. A fixed random seed gives the illustrative uncertainty replay in [results.txt](results.txt). Inputs are from the two papers above, plus the [Wu et al. DR3 comparison](https://doi.org/10.1051/0004-6361/202555477) as quoted by Sawala et al. This independent sensitivity check has not been peer reviewed.
