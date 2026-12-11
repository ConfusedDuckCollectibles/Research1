# When this changing-dark-matter model predicts its strongest extra force

**Recalculation.** A December 2026 model lets dark-matter particles lose about 6% of their mass while matching a conventional expansion history. At its published best-fit parameters, the extra attraction **between dark-matter particles** peaks at about **14–15% of gravity near redshift 3.6**, not near the present epoch. A separate, later episode near **redshift 0.76** has negative curvature in the scalar's effective potential, even though the scalar has positive kinetic energy. The curvature corresponds to a comoving scale of about **0.0022–0.0025 h/Mpc** at the episode minimum. These are predictions of the specified model, not a detection of a new force or evidence that dark matter has changed mass.

We checked [La Penna et al., arXiv:2612.17194v1](https://arxiv.org/abs/2612.17194v1), specifically the reconstructed late-transition profile (eq. 15b) and the two best-fit rows of Table 4. We did not rerun the cosmological likelihood. The distinction matters: the recent [potential-independent coupling bound](https://arxiv.org/abs/2611.12792) gives a lower limit on *some* coupling, whereas this calculation gives the time, magnitude, and effective-potential curvature of these two specific fitted profiles.

| Fit from Table 4 | Extra attraction at z=0.05 | Peak extra attraction | Later minimum of effective curvature | Comoving scale at curvature minimum |
|---|---:|---:|---:|---:|
| With galaxy full-shape data | 0.00085% | 14.88% at z=3.566 | −69.66 H² at z=0.762 | 0.00245 h/Mpc |
| Without galaxy full-shape data | 0.00079% | 14.37% at z=3.569 | −56.61 H² at z=0.765 | 0.00222 h/Mpc |

The force column is the short-distance limit relative to the scalar's curvature length, `2 beta²`, and applies to two dark-matter particles, not to ordinary matter. The orders-of-magnitude difference across epochs is why the [nearby-galaxy warp constraint](https://arxiv.org/abs/2610.24618) cannot simply be applied at the early peak.

## What we reconstructed

Use `x = ln(a)`, a reduced-Planck-mass-normalized field `u = phi/Mp`, and `g = m_DM/m_reference`. Set `K = rho_phi + p_phi` and `V = (rho_phi-p_phi)/2` with the published density and pressure matching prescription. Then

```text
du/dx = sqrt(K / (Mp² H²))
beta = (d ln g / dx) / (du/dx)
```

At fixed physical dark-matter **number** density, the scalar effective potential is `V(phi) + n_DM m_DM(phi)`. Its curvature is `m_eff² = V_phi_phi + n_DM m_DM_phi_phi`. Evaluate both terms by converting derivatives in `x` to derivatives in `phi`. Holding dark-matter energy density fixed instead would miss a contribution from the changing particle mass. As a separate cross-check, differentiate the background field equation and remove the explicit dilution of the conserved number density. The code compares both forms, and a separate implementation evaluates analytic scale-factor derivatives.

The late negative-curvature interval at the central rounded inputs is approximately z=0.085–1.141 with full-shape data and z=0.088–1.164 without. Interval arithmetic at z=0.75 keeps the kinetic term positive and the curvature below −28 H² for both fits when the published inputs vary within half a last displayed digit, allowing uncoupled present-day matter 0.047–0.051 and radiation 0–0.00011 in background density fractions. The nominal reconstruction uses 0.049 for baryons and the paper's matter bookkeeping that neglects the small massive-neutrino term. At z=3.5 that same input box keeps the force coefficient between 0.138 and 0.155. These boxes test input rounding in the reconstruction, **not** the observational posterior.

For a scalar Fourier mode with other perturbations held fixed, `k_sign = a sqrt(-m_eff²)/c` is where the gradient term cancels the negative curvature. It is not a predicted cutoff in galaxy counts. A negative local curvature is **not**, by itself, a demonstrated growing mode of the full coupled metric, scalar and matter equations, and it is not a ghost or a negative sound speed. The later curvature scale is well below the galaxy full-shape likelihood's minimum wavenumber of 0.02 h/Mpc. The full paper also uses CMB data; we did not test which effects are already present in its Boltzmann solver or how the fit changes. A useful independent test would evolve and report the largest-scale coupled modes with the saved best-fit inputs and initial conditions.

The paper also fits a different model, an explicit smooth step in the mass as a function of field value (eq. 21). Its quoted parameters imply a peak short-distance coefficient of about 0.36 or 0.55 **if the field traverses the step midpoint region**. We include the exact tanh-profile maximum as a separate check, not the redshift or curvature history of that model. The two reconstructions should not share a quoted force peak merely because their expansion fits are similar.

## Replay

Run `python3 replay.py` with `mpmath` installed, and compare with `expected.txt`. The calculation uses the primary paper's displayed parameters; no private chains, telescope data, author code, or figures are redistributed. For the distinction between a scalar curvature diagnostic and instabilities of the full coupled system, see [Bean, Flanagan & Trodden](https://arxiv.org/abs/0709.1128).

Prepared with AI assistance. Not externally peer reviewed.
