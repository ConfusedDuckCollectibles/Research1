# Does 2024 YM5 stay in step with Venus?

**The answer depends on how long it has to stay in step.** In an independent run using NASA/JPL's published orbit and uncertainty, 158 of 256 simulated orbits for 2024 YM5 passed a no-full-turn test for 250 years on either side of the starting epoch. Only **66 of 256** passed for 1,000 years on either side. Two numerical cross-checks put that longer-window fraction near **30%**. By contrast, every tested orbit for the newly discovered Venus co-orbital **2026 LO4** passed the same 1,000-year test.

A co-orbital goes around the Sun in roughly the same time as a planet. To distinguish a shared rhythm from mere proximity, track the difference between their mean orbital longitudes. In a sustained resonance that difference oscillates within a bounded range instead of repeatedly wrapping around. This audit counts a sampled trajectory as passing if its **continuous, unwrapped longitude difference spans less than 360°** in the specified window. That is a finite-window diagnostic, not proof of perpetual resonance; a slow one-way drift can also pass a short window. In the 1,000-year samples for YM5, the passing orbits also showed sizable motion in both directions in each half-window.

## Main results

| Orbit and replay | Simulated orbits | Both sides, ±250 yr | Both sides, ±500 yr | Both sides, ±1,000 yr |
| --- | ---: | ---: | ---: | ---: |
| 2024 YM5, MERCURIUS 4-day step | 256 | 158 | 87 | 66 |
| 2024 YM5, MERCURIUS 2-day step | 128 | 78 | 46 | 39 |
| 2024 YM5, TRACE 3-day step | 48 | 27 | 16 | 14 |
| 2026 LO4, MERCURIUS 4-day step | 40 | 40 | 40 | 40 |
| 2026 LO4, WHFast 2-day step | 40 | 40 | 40 | 40 |
| 2026 EO, MERCURIUS 4-day step | 40 | 0 | 0 | 0 |

The nominal YM5 orbit had a longitude range of about 691–694° in the forward 1,000-year window across the three integrations. In a smaller adaptive IAS15 check, 2 of 12 samples passed the two-sided ±800-year window; small samples alone give poor precision. The alternative integrations use overlapping draws from the same covariance, so their fractions must **not** be pooled as though they were independent data. Individual long trajectories differ, particularly backward, where Earth encounters can matter.

[Sheppard and colleagues](https://arxiv.org/html/2612.00135v1#S3.SS1) describe YM5 as a plausible candidate and note that some clones circulate. The public JPL orbit used here lists a **15-day arc and 23 observations**, rather than the eight-day arc noted in the preprint; this is a comparison of the published inputs, not a claim that the extra data were acquired after the paper. We reproduce the distinction between a strongly supported LO4 and a mostly circulating EO. For YM5, our result supports possible transient Venus resonance but does not support describing its participation as robust to a millennium on either side of the JPL fitting epoch. The sampled fractions are conditional on the orbit solution and dynamical model, not calibrated probabilities that the real asteroid is or is not a co-orbital.

LO4 also provides an internal positive control. The sampled orbit keeps positive Mercury and Earth radial-envelope gaps in both integrations (minimum about 0.109 and 0.113 au respectively), and nominal peak-to-peak cycles in these short integrations last about 330–335 years, close to the preprint's approximate 350-year scale. The audit does not test the preprint's much longer lifetime claims.

## Inputs and replay

- [JPL Small-Body Database API](https://ssd-api.jpl.nasa.gov/doc/sbdb.html): bundled snapshots preserve each orbit solution and its full covariance at the matching covariance epoch, in J2000 ecliptic elements. The reported covariance uses eccentricity, perihelion distance, time of perihelion passage, node, argument of perihelion and inclination. Each nominal solution and seeded multivariate Gaussian draw is converted to state vectors before integrating.
- [JPL DE440 short planetary ephemeris](https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de440s.bsp): initial barycentric states; [published masses](https://ssd.jpl.nasa.gov/astro_par.html). Includes the Sun and eight planetary systems as Newtonian point masses, with Earth and Moon combined. No relativistic, thermal-recoil, or minor-body perturbers; no new fit to the astrometry.
- At the LO4 covariance epoch, the independent element-to-state conversion agreed with the heliocentric J2000 ecliptic [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/) vector for the same solution to within half a meter in position.

Use Python with NumPy, SciPy, jplephem and REBOUND (tested with REBOUND 5.2.4). Download `de440s.bsp` into this directory; the SHA-256 of the input used was `c1c7feeab882263fc493a9d5a5b2ddd71b54826cdf65d8d17a76126b260a49f2`. Then run `bash replay.sh`. Close-encounter trajectories can diverge with small numerical differences; use the cross-method aggregate comparison rather than expecting identical individual trajectories across platforms.
