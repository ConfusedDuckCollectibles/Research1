# A BAO-only test of angular-distance scaling, without a low-redshift anchor

**Result.** For six DESI DR2 anisotropic BAO bins, a constant angular-distance reciprocity parameter of 0.92 gives a fit statistic of 33.78 if the radial distance curve is assumed linear between bins. With only positivity and monotonicity of that curve, the squared distance to the compatible data set drops to 4.53. A directly constructed smooth monotone history attains 4.87. This shows why an apparent exclusion using these bins alone depends on how the gaps are filled.

This does **not** establish that reciprocity is violated, solve the Hubble tension, or overturn the published joint constraints from BAO and cosmic chronometers. It is an independent, calibration-free sensitivity test, not a reconstruction of that joint likelihood.

## What is tested

Tiwari et al. [arXiv:2607.08654v2](https://arxiv.org/abs/2607.08654v2), especially Eq. 16 and Appendix A, examine an angular-only departure from reciprocity in a spatially flat geometry. In their convention, a parameter α multiplies the reported transverse distance to recover the radial integral. Let (M=D_M/r_d) and (G=D_H/r_d=c/(H r_d)). If α is constant over the observed interval and the radial BAO channel is unaffected, then
[
alpha [M(z_{i+1})-M(z_i)] = int_{z_i}^{z_{i+1}} G(z),dz .
]
Taking differences eliminates everything below the first observed radial bin, including the unmeasured low-redshift integral. The input bins span (z=0.510) to (2.330). Neither (H_0), the value of (r_d), nor a cosmic-chronometer anchor is fitted or supplied.

If (H(z)) is positive and nondecreasing, (G) is positive and nonincreasing. Consequently the allowed integral is between (Delta z,G_{i+1}) and (Delta z,G_i). These are simultaneous linear constraints on the 12 true BAO measurements for each fixed α. They characterize the closure of the monotone feasible set: any intermediate integral can be obtained by moving a step within the interval. All strictly intermediate integrals also have a smooth realization. One can use a symmetric smooth compactly supported transition whose center is fixed by the desired first moment. The construction and two independent constrained solvers are included.

## Numerical checks

| Assumption | α = 0.92 | α = 1 |
|---|---:|---:|
| Linear interpolation of (G(z)), five residuals with their induced covariance | 33.78 | 2.72 |
| Positive monotone (G(z)), minimum squared distance to the allowed 12-dimensional data set | 4.53 | 0.56 |

These are not two p-values from the same null distribution. Under the Gaussian compressed-data approximation, projecting the simultaneous 95% data ellipsoid produces a conservative compatibility set (0.864)–(1.203) for the monotone model. It is not a 95% Bayesian interval. The two shape assumptions yield different constraint sets, which is the point of the check.

For a sharper sensitivity exercise, impose a cap (S) on (-G'(z)) in units of (D_H/r_d) per unit redshift. If an interval has endpoint drop (deltage0), the integral bounds tighten by (delta^2/(2S)) on each side, with (deltale SDelta z). This follows from the earliest and latest allowed declines at the maximum slope. Inverting the same simultaneous ellipsoid at α = 0.92 gives a cap of about 13.05 at the boundary. This number describes the constructed test, not an observational prior on the expansion rate.

The smooth witness deliberately does not enforce a physical dark-energy model, CMB constraints, supernovae, a smoothness length scale, or evolution outside the BAO range. The compressed data are treated as Gaussian measurements at effective redshifts; we do not refit their clustering likelihoods. Neither non-metric mechanisms modifying radial BAO nor arbitrary redshift-dependent α are tested. The revision explicitly acknowledges that its joint constraint uses a chronometer and sound-horizon calibration; this note tests what can be learned by a different combination of observables, not a mistake in that statement.

## Reproduce

From this folder, with Python 3, NumPy and SciPy:

```sh
python fetch_data.py
python bao.py
python witness.py
```

Tested with NumPy 2.3.5 and SciPy 1.17.0. Inputs are downloaded at a pinned commit, hash checked, and their labels determine the column order, including the reversed radial/transverse ordering in the Lyα row. The primary DESI result is [DESI DR2 Results II](https://arxiv.org/abs/2503.14738); the Gaussian likelihood vector and covariance are the [DESI DR2 data packaged by Cobaya](https://github.com/CobayaSampler/bao_data/tree/bb0c1c9009dc76d1391300e169e8df38fd1096db/desi_bao_dr2). No catalog copies are bundled here.

AI-assisted; computationally cross-checked, not externally peer reviewed.
