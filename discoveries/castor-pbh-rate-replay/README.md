# Replaying the one-source CASTOR dark-matter forecast

A [2026 preprint, version 1](https://arxiv.org/abs/2611.38983v1) proposes watching a hypothetical UV-bright neutron star for brief flashes caused by tiny black holes passing in front of it. Section VI C and the orange curve in Fig. 3 report that a year watching one star at 1 kpc could test whether black holes of about 3.5 × 10⁻¹² solar masses make up 35% of dark matter. **The event rate from the printed model does not reproduce that sensitivity.** This is a check of a forecast, not a reanalysis of observed data.

## Start with a more generous experiment

With no observed events, a Poisson 90% upper limit corresponds to 2.302585 expected events. The predicted count is linear in the assumed dark-matter fraction, so a 35% limit needs **6.58 events per year if all dark matter consists of these lenses**.

At the stated mass and distance, Eq. (15) gives **0.0361 crossings per year** even if we detect every crossing within two Einstein radii, accept arbitrarily brief crossings and use the largest halo density anywhere within 1 kpc in place of the density along the entire sightline. This cap on impact parameter is deliberately more generous than the approximately 1.17–1.19 Einstein radii suggested by our illustrative point-source UV calculations for the preprint's 1.7× magnification threshold. Even allowing ten Einstein radii gives only 0.181 crossings per year. Matching 6.58 under these same optimistic assumptions would require accepting crossings out to about **364 Einstein radii**. These are conditional rate ceilings for the stated halo and one-source geometry, not instrument-independent bounds.

## Rate calculation

Let x denote the fraction of the observer–source distance D to the lens. For lens mass m, the Einstein radius is r_E(x) = √[4GmD x(1−x)/c²]. The expected count in time T for maximum dimensionless impact parameter Y, from Eq. (15), is

> N = T f √π v₀ (D/m) Y ∫₀¹ ρ(x) r_E(x) dx .

The same equation follows by multiplying the number density fρ/m by the strip width 2Yr_E, the mean transverse speed √π v₀/2 and the line-of-sight depth. For the published Einasto parameters, density over this volume is at most 0.01428773 solar masses per cubic parsec. Replacing ρ(x) with this maximum and using ∫₀¹√[x(1−x)]dx = π/8 yields the generous bound above directly.

To replay the stated 10 s duration cut from Eqs. (11) and (14), we integrate only transverse speeds below 2r_E√(Y²−y²)/(10 s) at each impact parameter y. We use the transit-weighted speed density proportional to v² exp[−(v/v₀)²] and apply the stated 0.60 acceptance. With Y ≈ 1.189, this gives approximately 0.000180 detected events per year at constant local density, or 0.000201 for the most favorable direction (toward the Galactic center). The two numerical implementations use different unit systems, quadrature methods and forms of the velocity integral. The discrepancy already appears in the optimistic no-duration check; it does not depend on modeling the details of photon-counting triggers.

## Reproduce

From this directory, with Python 3, NumPy, SciPy and mpmath:

```sh
python independent_rate.py
python rate_gate.py
```

- [independent_rate.py](independent_rate.py) uses parsecs, solar masses and years, and evaluates the constant-density bound in closed form; it checks the 10 s and 30 s integrals at two midpoint resolutions.
- [rate_gate.py](rate_gate.py) uses SI units and Gauss–Legendre quadrature. Its [wave kernel](wave_model.py) illustrates an 8.3 eV monochromatic weighting and a simple within-band weighting proportional to photon energy over 4.1–8.3 eV. Neither is claimed as a CASTOR throughput or source spectrum. The kernel writes local caches on first use. [Sample output](replay.txt) includes both calculations.
- Primary input: Choheili, Ray & Bramante, arXiv:2611.38983v1, Eqs. (11)–(15), Fig. 3 and Sec. VI C. The source PDF used here has SHA-256 `f325a4224f7e936cc68101de92fffea52f6044c5c31c8ce81e5d8a76695a6ba5`.

This does not identify the cause of the mismatch, supply a replacement instrument forecast, or change existing observational limits. A useful reconciliation would report the uncut Eq. (15) crossing count and the numerator and denominator of the recovery fraction for the single 1 kpc source at the plotted mass.
