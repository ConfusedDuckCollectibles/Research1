# How much of the satellite-era sea-level speed-up came from the polar ice sheets?

Using the same matched records from 1993 to 2023, Greenland and Antarctica account for **40–43% of the fitted steady acceleration**, but **28–30% of the fitted increase in the rate of sea-level rise at the start of 2012**. These percentages answer different questions. Neither includes mountain glaciers. The result does not establish what caused the remainder.

The quantitative comparison bridges the quadratic-fit sea-level budget in [Nie et al.](https://doi.org/10.1029/2026GL123478) and the breakpoint analysis in [Leclercq et al.](https://doi.org/10.1038/s43247-025-03149-5). Nie et al. obtained 51% for the two ice sheets using their own gravimetry and a larger sea-level product ensemble; we use the public [IMBIE 2026 cumulative ice-sheet series](https://doi.org/10.5285/128c5e33-5224-4197-82f0-19dcc95b80a0) and two public altimetry products. Leclercq et al. had already suggested that ice sheets were a lesser contributor to the early-2010s shift. The contribution here is the matched comparison, including a check of how much of the apparent sharpness survives removal of polar ice.

## Results on the same monthly grid

| Model quantity | Colorado sea level | NOAA sea level | Greenland + Antarctica |
|---|---:|---:|---:|
| Constant acceleration, mm/yr² | 0.08550 | 0.07873 | 0.03403 |
| Change in rate at fixed 2012 breakpoint, mm/yr | 1.62106 | 1.51719 | 0.45359 |
| Change in rate after subtracting the two ice sheets, mm/yr | 1.16747 | 1.06359 | Not applicable |

The differences in shares are about 12 and 13 percentage points. Under a conditional circular residual-block replay with common draws across estimates, for 12–48-month blocks the paired hinge-minus-quadratic share differences have illustrative 95% intervals spanning approximately −17 to −8 points for Colorado and −20 to −9 points for NOAA. These are not full uncertainty intervals: the underlying records can share errors, and the calculation does not propagate the ice-sheet measurement systematics. Annual averaging, a later Colorado release, and NOAA's alternate processing product leave the point estimates close. Moving the fixed breakpoint between 2010 and 2014 yields polar shares of 24–37%.

The remaining sea-level rise after subtracting the two ice sheets still favors a rate transition over a constant acceleration in these products. But an instantaneous transition is hard to distinguish from a multi-year transition in that remainder. With a free midpoint searched on the same monthly grid, a smooth transition lasting 2.20 years from 10% to 90% of the fitted rate change increases the best residual RMS only from 3.139 to 3.146 mm (Colorado remainder), and from 3.011 to 3.017 mm (NOAA remainder). Even a 4.39-year transition is not consistently excluded by conditional residual-block tests. This does not identify a physical step or show which remaining process changed.

A separate window check reproduces a known reversal: over 2005–2023, the fitted polar ice-sheet acceleration is −0.043 mm/yr² while the altimetric acceleration is still positive in the two products. The ice sheets still raise sea level in this window; a negative acceleration means their contribution grows more slowly, not that it reverses. [Earlier work](https://doi.org/10.1126/sciadv.aea0652) already found a deceleration of these contributions in this window; this rerun is not a new discovery of that reversal.

## Method and limitations

- Put 372 January 1993–December 2023 months at a regular decimal-month grid and linearly interpolate the published season-removed altimetry records to those midpoints. Use one IMBIE value per matching calendar month; flip the sign of the cumulative mass anomaly to obtain the sea-level contribution. NOAA's missing mission fields are ignored; on rows where more than one is present, average available values.
- Fit each record and their differences with the same unweighted least-squares design: intercept + rate + half-time-squared term, or intercept + rate + nonnegative hinge at 2012. Holding input and design fixed makes the coefficient on the residual exactly the difference of the coefficients. The hinge center is taken from the prior literature, not selected using the ice data.
- The smooth version replaces max(t−k,0) with w·log(1+exp((t−k)/w)). For width tests, optimize the center k on a monthly grid from 2007 through 2016, repeat the same search in each bootstrap sample, and compare the hinge to each specified smooth width. The 10–90% width in rate is 2·log(9)·w. The width and paired-share intervals are conditional comparisons, not a full observational budget closure.
- The residual includes all unmodeled components and errors; it is not a direct estimate of thermosteric expansion. The two altimetry products share many satellites. Neither method isolates source causality or supports a future extrapolation. The IMBIE source aggregates multiple measurements and reports time-varying coverage; its changes are not treated as independent monthly observations.

Altimetry data are provided by NOAA Laboratory for Satellite Altimetry. This analysis also uses the University of Colorado Sea Level Research Group and the NERC EDS UK Polar Data Centre's IMBIE files; credits and source locators are in the fetcher and above.

## Replay

Use Python and NumPy. No source datasets are redistributed. Run `python fetch.py`, `sha256sum -c source-sha256.txt`, then `python estimate.py`, `python stress.py`, `python ramp.py`, `python width.py` and `python variants.py`. NOAA products are live; a changed hash calls for logging the updated version and recomputing, not assuming exact numerical identity. Variants includes a second, closed-form moment-projection calculation that checks the point coefficients against the least-squares implementation. The included tables record the original run.

AI-assisted research; not externally peer reviewed.
