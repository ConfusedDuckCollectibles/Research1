# Two sign inconsistencies in the Sagittarius A* dark-drag evolution equations

Equations (8) and (9) of Gustafson, Shoemaker and Takhistov's [*Probing dark matter interactions with stellar motion near Sagittarius A\**](https://doi.org/10.1103/mjzl-ymsz), *Physical Review D* 114, L091704 (2026), use incompatible sign conventions. **With the paper's Eq. (8) definition, the printed orbit-averaged Eq. (9) makes a braking force increase the semimajor axis.** Both orbit-averaged equations, (9) and (10), need a minus sign if Eq. (8) is left unchanged. This concerns the written derivation of the long-term survival bounds. It does not show that those published numerical bounds were computed with the wrong sign.

## Energy check

Let `μ = G M_BH` and let `v` denote speed. The parallel drag component in Eq. (8) has acceleration `−ε v_vector/v³`, so `ε > 0` is braking. For the Kepler orbit, the specific energy is `E = −μ/(2a)` and its drag derivative is `dE/dt = −ε/v`. It follows directly that the instantaneous rate of change of `a` is `−2a²ε/(μv)`, always negative for nonzero drag. Averaging with the positive time weight in Eq. (7) gives the negative of the printed Eq. (9). In the circular normalized limit `μ = a = 1` and constant `ε`, Eq. (9) gives `+2ε`; the energy check gives `−2ε`.

The angular momentum magnitude `h` obeys `(dh/dt)/h = −ε/v³`. Differentiating `e² = 1 + 2Eh²/μ²` gives `de/dt = −2ε(e + cos(f))/v³` for nonzero eccentricity. The same time weighting gives the negative of Eq. (10). This does **not** imply that drag always decreases eccentricity, since the integrand contains a term that changes sign around the orbit.

The [method cited by the paper](https://arxiv.org/abs/1611.06573) uses the opposite definition of the coefficient in its Eq. (14), with no preceding minus sign. Under that convention the coefficient for braking is negative, so a plus sign in front of its semimajor-axis average is consistent. This distinction matters when transferring the equations.

## Independent numerical check

`python check.py` uses NumPy and SciPy. It integrates the position and velocity directly through one Keplerian period under a weak test drag and computes the final semimajor axis and eccentricity from the state. It also integrates the printed right-hand sides by quadrature, without using them in the trajectory solver. At initial eccentricity 0.886 the printed semimajor-axis rate is **+3.41 × 10⁻⁸** in test units; the direct rate is **−3.41 × 10⁻⁸**. The eccentricity rates also have opposite signs in the noncircular tests. See [expected output](results.txt).

The [authors' public preprint supplement](https://arxiv.org/pdf/2510.07387) plots shrinking orbits in its Figure 4, suggesting the numerical implementation may already follow the physically correct sign. The paper lists supporting data as available on request; no original simulation code was available for this check. We did not recompute the lifetime contours or the separate limits based on short-term astrometric deviations. This note has not been externally peer reviewed.
