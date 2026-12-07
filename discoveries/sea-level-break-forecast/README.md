# A sea-level breakpoint fits the past better, but loses a short-horizon forecast test

A model that changes the pace of sea-level rise around 2011 fits the entire satellite record better than a smooth acceleration curve. That advantage reverses when the models predict observations they were not fitted to. In a retrospective comparison across three public processing products, the smooth curve had **28–48% lower mean two-year forecast error** than a fitted breakpoint on annual averages. This is a comparison of empirical models, not an estimate of future sea level or a finding that a physical regime change did not happen.

| Product | Full-period annual residual sum of squares: quadratic / fitted break (mm²) | Mean two-year annual forecast RMSE: quadratic / fitted break (mm) |
|:--|--:|--:|
| University of Colorado | 201.22 / 132.46 | 1.507 / 2.887 |
| NOAA | 171.43 / 110.76 | 1.488 / 2.065 |
| NASA | 125.43 / 93.81 | 1.406 / 2.526 |

## Test design

- Use the complete calendar years 1993–2024, shared by the three pinned source snapshots. Average both dates and height within each calendar year, without filling gaps. Sensitivity uses twelve equal fractional-year bins per year.
- Compare an intercept and straight trend, a quadratic, a continuous broken line fixed at the start of 2012, and a continuous broken line whose knot minimizes training residuals over a monthly grid from 2002 through 2018. All models use ordinary least squares; singular fits are skipped. Use the same split and dates for all models within each product.
- Begin training in 1993. For the main comparison, fit only data strictly before January 1 of each forecast origin (2016 through 2023) and predict the two ensuing years without shifting the forecast to a withheld data point. Calculate one RMSE per fold and average them with equal weight. The reported percentages use unrounded mean RMSEs and the fitted-break mean as denominator.
- Lower average error for the quadratic also holds for two-, three-, and four-year windows with fractional-year bins, and against the fixed break. Annual one-year scores were near-tied for NOAA (1.425 versus 1.433 mm for the free break). For the main annual test the quadratic won on six of eight origins in Colorado and NASA, and five of eight in NOAA. The annual two-year direction holds if the 2017 origin is omitted. These are descriptive comparisons: horizons overlap, forecasts are not independent, and the three products process much of the same satellite data.
- NOAA's primary calculation averages available reference-mission columns per timestamp. Taking the last nonempty mission column gives the same annual two-year ordering. No linear adjustment for glacial isostasy is needed for this comparison: the intercept and slope absorb a constant and a linear trend exactly. The NASA short-bin scores include appreciable within-year variation and are not a separately season-adjusted analysis.

The result addresses a prediction question, not publication priority or the physical cause of the recent acceleration. Leclercq et al. compared contemporaneous fit and reported an early-2010s change point; the lower full-record residual sum of squares here is consistent with that finding. The comparison uses reprocessed source releases downloaded after the forecast years, not archived real-time data vintages. It does not compare forecasts from physical climate models, extrapolate mid-century outcomes, or reassign Greenland and Antarctica's contributions to sea-level rise.

## Replay

With Python 3 and NumPy, run `python replay.py` and then `python verify.py` from this directory. The first run downloads the public source files and checks their SHA-256 digests. If NOAA updates the URL, supply the checked snapshot under the name `NOAA.source` or explicitly disclose a new-data rerun. The annual fit, fold scores, and full-record residual sums are cross-checked using a separate scalar orthogonal projection implementation; both use the same source decoder. The replay output is in [results.txt](results.txt).

Sources: [Leclercq et al. (2026)](https://doi.org/10.1038/s43247-025-03149-5); [Nie et al. (2026)](https://doi.org/10.1029/2026GL123478); [Nerem et al. (2022)](https://doi.org/10.1029/2021EF002290); [Colorado release 2026_rel2](https://sealevel.colorado.edu/files/2026_rel2/gmsl_2026rel2_seasons_rmvd.txt); [Willis, Hamlington and Fournier, NASA trajectory dataset](https://doi.org/10.5281/zenodo.18649998), observations column only. Altimetry data are provided by [NOAA Laboratory for Satellite Altimetry](https://www.star.nesdis.noaa.gov/socd/lsa/SeaLevelRise/LSA_SLR_timeseries.php).
