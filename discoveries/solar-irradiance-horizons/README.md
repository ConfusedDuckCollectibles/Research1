# A millennial solar-irradiance estimate checked against JPL Horizons

**The mean distance-driven solar flux is slightly lower, not 7 W/m² higher, in 2700 than in 1700 in an independent replay using NASA/JPL's heliocentric ephemeris.** The orbital-only change is −0.01505 W/m² in 6-hour integration, about one part in 91,000 of the incident flux. The same calendar day, July 1, gives a positive change, but it is **not** a year average.

This is a focused reproducibility check on Zharkova and Vasilieva, [*How constant is solar radiation over the millennia*](https://arxiv.org/abs/2612.02812v2), §2.2.2. That section applies an inverse-square calculation to individual distances and associates it with a +7 W/m² increase from the post-Maunder baseline by 2700. The preprint separately reports a declining annual series; this replay does not contradict the direction of that annual series for this pair of years.

| Quantity | 1700 | 2700 | Change |
|---|---:|---:|---:|
| Actual July 1 Sun–Earth center distance, AU | 1.016805802 | 1.015764608 | −0.001041194 |
| Flux at 1 AU fixed at 1366 W/m²; annual mean, daily samples | 1366.161818519 | 1366.147027710 | −0.014790809 |
| Same flux, annual mean, six-hour trapezoid | 1366.161876032 | 1366.146826694 | −0.015049338 |

If instead 1366 W/m² is assigned to **July 1, 1700**, the same-date July 1 result in 2700 increases by **2.80183 W/m²**. With that normalization the full-year results still decrease, by **0.01556 W/m²** on the six-hour grid. The annual result is invariant in sign to any common positive normalization. This does not assume that the undocumented dates behind the §2.2.2 values are July 1. It checks an explicitly anchored same-calendar-day interpretation and the corresponding full-year interpretation separately.

## Reproduce

Run `python3 replay.py` (standard library; public HTTPS access to NASA/JPL required). The program fetches geometric **Earth (399) relative to Sun (10)** vectors and reported ranges from the [Horizons API](https://ssd-api.jpl.nasa.gov/doc/horizons.html), TDB, AU and days. It cross-checks all daily sample norms against independently parsed scalar ranges, then recomputes the integral using directly reported six-hour ranges and trapezoid weights. Both years in this comparison have 365 days in Horizons, so no leap-day correction is involved. The two paths share the same DE441 ephemeris; this is a numerical cross-check, not an independent planetary ephemeris.

These figures describe flux on a surface normal to sunlight at Earth's location, with intrinsic solar luminosity held fixed. They do not model solar magnetism, latitudinal or seasonal insolation, Earth's albedo, atmospheric response, temperature, or the paper's wavelet analysis. A [different earlier paper's retraction notice](https://www.nature.com/articles/s41598-020-61020-3) motivates strictly checking the coordinate origin; this replay uses the Sun–Earth separation, not either body's distance to the solar system barycenter.
