# A factor-of-two check on the dust striking Saturn’s rings

**The two sides of a flat ring are already counted in the projected cross section used in one recent age model.** When that cross section is combined with the paper’s stated *one-sided* dust flux, the printed deposition equation supplies only half the expected flux in the straight-line limit. An angular integral and an independent orbit calculation check the conversion.

This is an audit of a contribution to the ring age debate, not a measurement of when the rings formed.

## The check you can do on paper

Let (n_infty) be the dust number density and (u) the speed in an isotropic incoming population. If every grain has mass (m), the one-sided flux on a flat plate is (F_infty=mn_infty u/4). This is the definition used by [Kempf et al. (2023)](https://doi.org/10.1126/sciadv.adf8537), explicitly derived in their supplement, Eq. S43. In the non-focusing, unshielded limit, an opaque ring must therefore receive (2F_infty) per unit area, one (F_infty) on each face.

[Ricerchi & Crida (2026), §§2.2 and 3.1.1 and Appendix A](https://doi.org/10.1016/j.icarus.2026.117029) average the incoming cross section over all directions. A flat disk of area (A) presents average area (A/2), so their angle-averaged (F_g^*) approaches 0.5 in that limit. Their Eq. 11 multiplies it by (2F_infty) for an opaque disk; the result is (F_infty), not the two-sided (2F_infty). The same equations appear in the [accepted open manuscript](https://arxiv.org/html/2603.04102v1).

The conversion follows from the total rate for a target with mean cross section (sigma): (mn_infty u,sigma =4F_inftysigma). If a model parameter is the derivative (dsigma/dA), its associated rate per unit area is therefore (4F_infty(dsigma/dA)), or (2F_infty) times a focusing factor normalized to a flat plate's own (A/2) reference. This statement concerns the normalization of the rate; the radial derivative of a cumulative cross section need not equal the local hit rate in a fixed disk whose inner and outer radii do not change.

## Independent checks with gravity

We modeled Saturn as a spherical opaque body, the incoming population as isotropic and monoenergetic, and the ring as a fixed opaque annulus from 1.24 to 2.27 Saturn radii. These are controlled assumptions, not a description of all dust or ring material.

- **Angular integration** follows the density and speed changes from phase-space conservation, removing trajectories blocked by Saturn or by an earlier crossing through the ring.
- **Orbit tracing** draws incoming directions and impact offsets on the far-field plane, constructs each Kepler hyperbola, and counts its first unblocked ring crossing. The two methods agree within 0.43% on all 20 speed and radial-band checks.

At 1.8 Saturn radii and (u=6.8) km/s, the printed focusing prescription is about 6.65 when multiplied as in Eq. 11. Converting the same coefficient to flat-plate normalization gives 13.30. Our fixed-annulus first-hit calculation gives 14.44; the independent ray calculation for the 1.76–1.84 Saturn radii band gives 14.49, compared with 14.44 from angular integration. The difference between 13.30 and 14.44 is a separate geometry/model difference, not part of the exact factor-of-two conversion.

Correcting only that conversion would halve a fixed-flux, fixed-retention linear exposure time calculated with the inconsistent normalization. It is not a correction to every time in the original work: a self-consistent real-world estimate needs the same velocity distribution and detector selection when inferring the incident flux, plus ring opacity, angular anisotropy, dust retention and loss. In particular, Kempf et al. used 4.3 km/s when deriving their published incident flux, so it should not simply be treated as an independently recalibrated flux at 6.8 km/s.

## Reproduce

Run with Python 3 and the dependencies in `requirements.txt`:

```sh
python flux.py
python rays.py
```

[Technical derivation](METHODS.md) · [Reference run](replay.txt)

Original AI-assisted Research1 analysis. Not peer reviewed or reviewed by the cited authors. No third-party data or figures are redistributed here.
