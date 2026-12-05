# Can a deeper cluster potential reconcile Omega Centauri’s fast stars with a small black hole?

**A roughly 10% deeper escape-speed allowance does not close the gap at the published central measurements.** If the proposed central object has 6,000 solar masses, the five fast stars need a background escape speed of at least **73.44 km/s** to be gravitationally bound to the cluster in this simplified model. Raising the original 62 km/s by 10% gives 68.2 km/s; at that speed the same geometry requires a central point mass of at least **7,012 solar masses**. Measurement uncertainty can close this nominal gap. This is a reproducible consistency check, not a detection or a new black-hole mass estimate.

## Why the center cannot be moved to fix it

The two fastest well-measured stars, A and C, are 0.8084 arcseconds apart (0.021281 pc at 5.43 kpc). A point mass can bind each star only if it is close enough. Even putting the center at the most favorable position, the distances it is allowed to be from the two stars must add up to at least their separation.

For a star with speed v, a point mass M and a spatially constant background escape speed b, the maximum separation is r = 2GM/(v²−b²) when v>b; otherwise this test puts no limit on separation. Use each projected distance as a lower bound on true separation, and the measured speed on the sky plus a measured line-of-sight component where available. This gives a disk of possible centers for each star. The A/C disks cannot meet at 6,000 solar masses and 68.2 km/s: the radii add to only 0.018209 pc. The thresholds above follow where the disks first touch. The other three disks contain that tangent point in both calculations (E and F include their reported line-of-sight speeds). This makes the threshold sharp for the projected exercise, not for an orbit fit. Equality is the zero-binding-energy limit.

## What this does not settle

- The pulsar-timing study reports a model-dependent 3σ upper bound near 6,000 solar masses and describes a background escape speed about 10% higher than the one used in the fast-star paper. Here 68.2 km/s is a benchmark obtained by applying that percentage, not a reconstruction of its full fitted gravitational potential or posterior.
- At 68.2 km/s, offsetting input speeds toward lower values by one quoted standard error gives a floor of about 6,599 solar masses; doing so by three gives about 5,774. These are simultaneous sensitivity settings, **not confidence levels**. The stars may have unmeasured line-of-sight motion and distances. The calculation does not decide whether any star is passing through or escaping.
- An escape-speed budget for the entire cluster is not the same as requiring the stars to be on bound Kepler orbits around the point mass alone. The December 3 orbit preprint distinguishes those conditions and obtains a 32,000-solar-mass 99% credible lower limit **conditional** on its orbit model. Neither that posterior nor the pulsar posterior is refit here. An explicit joint analysis needs a spatially varying potential, fast-star selection, and the uncertainty in the observations.

## Replay

Run `python replay.py` (NumPy) for the five-disk search and `node independent.mjs` for an independent closed-form two-disk calculation and five-star check. Inputs use the rounded positions and velocities in Table A1 of the December preprint. The sky-only 62 km/s replay gives 8,091 solar masses, close to the original approximately 8,200 without reproducing its original positional precision.

Primary sources: [Häberle et al., Nature 2024](https://doi.org/10.1038/s41586-024-07511-z), [Bañares-Hernández et al., Astronomy & Astrophysics 2025, §8.3](https://doi.org/10.1051/0004-6361/202451763), and [Hénault-Brunet, Hayduk & Thompson, December 3 preprint, Table A1 and §4.1](https://arxiv.org/html/2612.05975v1).
