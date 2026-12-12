# 2010 WD81: a dynamical check of Neptune's 3:1 resonance

**The new trans-Neptunian object does more than orbit about three times more slowly than Neptune.** In these integrations its orbital phase relative to Neptune repeatedly swings back and forth around an offset rather than accumulating a full turn. The nominal JPL fit and two covariance-based extreme orbits retained the same asymmetric 3:1 phase lock for 10 million simulated years, while the argument of perihelion drifted substantially. This is a check of the catalogued body's dynamics, not a new object detection, evidence for Planet Nine, or a diameter measurement.

## What was tested

The discovery preprint [Han et al., arXiv:2611.18452](https://arxiv.org/abs/2611.18452) plots the object near the 3:1 line (Figure 3d). [MPEC 2026-X162](https://minorplanetcenter.net/mpec/K26/K26XG2.html) gives its designation and an osculating orbit. A [separate public account](https://www.nitter.cf/lamps_apple) also reported testing 3:1 trapping with its own fit. The present check makes no priority claim. It adds reproducible tests using the official JPL fit, correlated uncertainties, and an explicitly tracked apsidal angle.

- Primary test: the eccentricity-type angle Φ = 3λ − λₙ − 2ϖ, with λ the object's mean longitude, λₙ Neptune's and ϖ the object's longitude of perihelion. A period ratio near 3 is not sufficient; in the integrations Φ must remain in a bounded sector through many oscillations.
- All-planet integration, 500,000 years, 0.35-year WHFast time step: nominal plus 24 correlated Gaussian draws from the JPL covariance. The occupied Φ arcs span **100.7°–112.0°** including the nominal case; nominal midpoint **83.4°**. Dropping the inner planets and using a 0.6-year step gives essentially the same classification.
- Four-giant integration, 10 million years, 0.5-year step: nominal, plus two extremes in the local semimajor-axis gradient at ±3 standard deviations in the covariance metric, remain in bounded Φ arcs of **111.6°, 130.1°, and 105.9°**, respectively. Their arc midpoints are near **85.3°, 92.0°, and 83.6°**. A separate 0.8-year nominal integration gives an arc of **111.3°**. The time-series perihelion argument in the three 10-million-year tracks advances by about **169°, 273°, and 124°** from the initial value, even though its first-half-million-year motion looks confined. That short window does not demonstrate a second, Kozai-type phase lock.

## Reproduction and inputs

Requires Python, NumPy and REBOUND (tested on 5.2.4). From this directory:

```sh
python replay.py full .35 500000 24
python replay.py giants .6 500000 24
python replay.py giants-ext .5 10000000 0
python replay.py giants .8 10000000 0
```

The mode controls the perturbers; trailing values are the integrator step in Julian years, duration in years, and number of seed-fixed random draws. The extreme mode with zero random draws adds the two targeted extremes. All output times use an interval of 100 years in the clone runs and 500 years in the long runs. The code prints angle arcs and writes time series (columns: a, e, Φ, 3λ − λₙ − 2Ω, ω, i, q; angles in radians). The first reported angular statistic is the span of the unwrapped angle in turns, not a count of completed revolutions.

`fit.json` preserves numerical facts from [JPL SBDB](https://ssd-api.jpl.nasa.gov/sbdb.api?sstr=2010%20WD81&cov=mat&full-prec=1), solution 1 (2026-12-10), with elements at the covariance epoch **JD 2456341.5 TDB**, not the outer API's element epoch. `states.json` contains [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/) barycentric geometric ecliptic-J2000 vectors at that epoch in AU and AU/day, including an independent table lookup of the same object's fit for checking coordinate conversion. The resulting initial position agrees with that vector to about 3.1×10⁻¹³ AU. Planetary masses are [JPL DE440 values](https://ssd.jpl.nasa.gov/astro_par.html). For background on the asymmetric islands and the distinction between resonant and apsidal angles see [Alves-Carmo et al., A&A (2023)](https://doi.org/10.1051/0004-6361/202244982).

This is a test-particle Newtonian model with the Sun and planetary-system masses; it omits small bodies, relativity, and nongravitational terms. Covariance draws are not independent observations or a rigorous confidence bound. We do not infer Solar System-age stability or the past capture mechanism. AI-assisted analysis; not peer reviewed.
