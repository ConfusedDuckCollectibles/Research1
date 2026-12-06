# How far can synchronous rotation explain the KELT-20b iron-line shift?

[De Lia et al., arXiv:2612.05441v1](https://arxiv.org/abs/2612.05441v1) report different Doppler centroids for strong and weak iron lines in a single transit of this ultra-hot Jupiter. **The same-element shift is comparable to the maximum separation of opposite rotating limbs, not larger than that maximum. Explaining it with rotation and a shared wind shift alone would, however, require extreme separation of the iron lines' contributions at their central fitted velocities.**

## The rotation bound depends on which regions are being compared

The paper discusses a pole-versus-equator comparison of about 2.4 km/s. That is not the same as permitting the two line groups to give different weights to the approaching and receding limbs. With the radius and orbital period in its Table A.1 and the [IAU nominal Jovian equatorial radius](https://doi.org/10.3847/0004-6256/152/2/41), the synchronous surface speed is **2.596 km/s**. The largest signed span is **5.193 km/s** at the central radius (4.968–5.402 using the reported radius endpoints). These are ideal upper bounds: projecting away from the line of sight or allowing substantial absorption from slower regions does not increase them.

Table 1 gives these signed centroid differences:

| Contrast | Central difference | Nominal fitting standard error if independent |
|---|---:|---:|
| Weak vs. strong iron | 5.18 km/s | 0.76 km/s |
| Weak iron vs. magnesium | 6.42 km/s | 0.59 km/s |

The iron contrast alone does not kinematically exclude opposite-limb weighting. In a two-point mixture at ±2.596 km/s it requires a **99.75 percentage-point difference** in the two groups' approaching-limb fractions. The required separation is 95.88 points at the upper radius endpoint, holding the fitted centroids fixed. Lower iron differences within the fitting uncertainty admit less extreme weighting. A contrast between different species exceeds the central span, but its nominal residual is about 1.23 km/s; unknown covariance, pressure assignments, and selection of the endpoints prevent treating that calculation as a detection of magnetic drag.

## A check phase-resolved spectra could make

For arbitrary absorption weights on projected speeds in ([-V,V]), a common nonrotational shift cancels from the centroid difference (d). If (d>V), both rotational means must have absolute value at least (d-V), so the **rotational contribution alone** to either group's velocity standard deviation is at most (sqrt{d(2V-d)}). This follows from (mathbb E[v^2]le V^2). At the central radius and iron difference this ceiling is **0.259 km/s**; it rises to 1.073 km/s at the upper radius and is sensitive to the centroid uncertainties. A line-width comparison would have to isolate rotation from instrumental, thermal, and other broadening. Phase-resolved same-element measurements could also test whether the groups mostly come from opposite limbs.

If the two line groups both weight the same limb more strongly, their rotational means have the same sign in the two-point model and the span is only (V), not (2V). Opposite dominance is therefore the extra assumption behind this alternative; it was not established here.

The main pressure ordering is not easily erased in the fitted data: the published iron log-pressure ranges remain ordered, and a common-intercept weighted fit to the tabulated central velocities retains a positive pressure slope throughout the stated pressure boxes (with or without tentative weak chromium). These are sensitivity checks under the stated inputs, not a spectra re-reduction or a measurement of the field. Atmospheric height, latitudinal rotation, and the line profiles are not separately inferred here.

## Replay

Run `python audit.py` with NumPy and SciPy. The script checks the exact variance identity, pressure-box sign, and best shared-offset velocity interval with two independent optimization paths; no telescope data are redistributed.
