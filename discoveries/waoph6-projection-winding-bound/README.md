# Can a tilt error hide the winding of WaOph 6's spiral?

A spiral in a planet-forming disk winds up if its inner and outer ends turn at different speeds. An apparent twist can also come from correcting an inclined telescope view with the wrong angle. We calculated how large that second effect could be for WaOph 6, explicitly allowing the bad correction to move the spiral both **around** the image and **between** the radii being compared.

**Result:** Over the reported 7.78 years, a spiral turning with the gas would accumulate **8.32°** of winding between 34 and 60 au. In a planar logarithmic-spiral model at a pitch of 11.5°, the published profiled grid geometry can hide at most **1.77°** of that winding if the joint-fit orientation is the true orientation. For the published profiled analytic geometry, the ceiling is **4.36°**. Thus, for those inputs, projection error alone cannot erase the expected winding. This is a check on a specific geometric explanation, not a new fit to the ALMA measurements.

## Which geometry matters?

The basic inputs come from [Viaux et al., Extended Data Table 1](https://arxiv.org/html/2612.08397v1), their stellar mass of 1.056 solar masses, and the ALMA pitch estimate of 11.5° for one arm in [Huang et al., Table 3](https://doi.org/10.3847/2041-8213/aaf7a0). The other reported arm has a similar fitted pitch. These caps allow any starting azimuth, and are for the true orientation fixed to the quoted joint value.

| Deprojection geometry used | Max false winding for a rigid spiral | Max shift of true gas-like winding |
| --- | ---: | ---: |
| Profiled grid templates | 1.64° | 1.77° |
| Profiled analytic templates | 4.19° | 4.36° |
| Fit each epoch's rings and spiral separately | 5.72° | 6.31° |
| Fit each epoch's axisymmetric light alone | 10.97° | 11.34° |

The last row is a loose upper bound, not evidence that the axisymmetric geometry really hides the winding. For a second test, we made synthetic spirals and numerically traced them at the same *inferred* radii after projection and deprojection. Allowing either handedness, pitch 10–20°, a common true inclination of 47–48°, position angle of 173–175°, and 0–10° of rigid reference rotation, the optimization found bias magnitudes up to about 1.57° for the profiled grid and 3.65° for the profiled analytic geometry in the gas-winding model. This broader numerical test is not a certified bound. The stricter table above uses an analytic bound at the fixed orientation.

## Where the bound comes from

Let the disk-plane direction be $v(\theta)=(\cos\theta,\sin\theta)$, with true point $r v(\theta)$. Projecting with the true inclination and position angle, then deprojecting with the fitted ones, gives a two-dimensional linear map $M$. The inferred radius becomes $r\|Mv\|$ and the inferred azimuth becomes $\arg(Mv)$.

For a logarithmic spiral $\theta=\mathrm{const}+k\log r$, where $|k|=\cot(\mathrm{pitch})$, the phase error at the inferred radius is
$$
\arg(Mv)-\theta-k\log\|Mv\|.
$$
Rotations in a singular-value decomposition only translate the phase or shift the input angle, so its range can be computed for $M=\operatorname{diag}(a,b)$. The derivative vanishes where $\cos(2\theta)-k\sin(2\theta)=-(a-b)/(a+b)$. Evaluating both extrema gives the exact single-epoch phase-error width. Adding both epochs' widths bounds their differential error at any two radii. For a truly winding spiral, we also add the largest extra phase shift from evaluating the Keplerian rotation at the shifted radius, bounded by its log-radius derivative and the extreme radial scale factors of the second map.

The analytic widths agree with an independent dense angular sweep. The synthetic fixed-radius calculation independently solves for the true radius corresponding to each inferred crest. Neither method includes astrometric center shifts, image noise, beam effects, unequal visibility sampling or non-logarithmic spiral structure. The result supports the narrower conclusion that the specified projection errors alone cannot erase gas-like winding. It does not identify a planet or rule out a global disk mode.

## Replay

Requires Python, NumPy and SciPy. Run `python geometry.py` for the analytic bounds and mesh cross-check, and `python stress.py` for the broader forward-model search.
