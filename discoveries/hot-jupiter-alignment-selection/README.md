# How much could radial-velocity selection change the hot-Jupiter alignment result?

An independent sensitivity calculation from published orbital summaries, not a replay of the raw observations. A December 2026 [preprint](https://arxiv.org/html/2612.06423v1#S6) fit orbital orientations for 17 pairs consisting of a transiting hot Jupiter and a known outer companion. Its model favored moderate alignment over randomly oriented orbital planes (log evidence ratio 5.61). The authors explicitly caution that choosing targets with known radial-velocity companions could favor systems seen more nearly edge-on.

We put a number on that caveat. When we approximate the published inclination posteriors and do **not** apply an inclination-dependent selection term, we obtain a log evidence ratio of **5.87**. With hypothetical detection efficiency proportional to the fourth power of sin(i), the log ratio is **−0.024**. That is approximately even odds under equal prior model odds. The calculation does **not** show that this was the actual detection efficiency. With a much weaker dependence, the alignment model still wins.

| Selection exponent a | Log evidence ratio, aligned population vs selected isotropy |
| ---: | ---: |
| 0 | 5.87 |
| 0.31 | 4.78 |
| 1 | 3.02 |
| 2 | 1.44 |
| 3 | 0.52 |
| 4 | −0.02 |
| 5 | −0.36 |

The equal-evidence point in this summary model is a = 3.944. For intuition, this efficiency would retain, relative to an edge-on orbit, about 26% of otherwise comparable systems with i = 45° and about 6.5% with i = 30°. Stronger selection is not assumed or estimated from the observed targets. The a = 0.31 row provides a scale comparison only: under a broad, unbounded power-law mass model dN/dlog M ∝ M^(−a) and a sharp projected-mass threshold, integrating from the threshold divided by sin(i) yields this selection form. The [Cumming et al. Keck sample](https://arxiv.org/abs/0803.3357) reported a projected mass-law exponent near −0.31 in a different mass/period range. It is not a calibration for these 17 heterogeneous systems.

## Method and limits

- `input.json` transcribes the outer-companion inclination medians and 68% interval offsets from [Appendix Table B2](https://arxiv.org/html/2612.06423v1#A2), with the inner period and outer median mass retained only for identification. `tap.csv` is a public [NASA Exoplanet Archive composite-table](https://exoplanetarchive.ipac.caltech.edu/docs/API_PS_columns.html) query on December 8, 2026. The fit fixes each inner inclination at that table's central value. It does not reuse the original joint parameter draws.
- Approximate each signed outer angle posterior with a split Gaussian in the angle, centered at the tabulated median and with scales set by the interval widths. For integration in x = cos(i), divide by the angular Jacobian sin(i). This is a fit to compressed summaries, not an exact reconstruction of multimodality or posterior tails.
- Both the isotropic and aligned population models get the **same** selection law, S(x) = (1 − x²)^(a/2). Normalize S(x) times each model density over x before calculating its evidence. The aligned density uses Equation (10) with the paper's log-uniform concentration prior on [0.1, 10,000]; exact isotropy uses concentration 0. Normalize separately for each star's inner inclination. The 700-point Gauss–Legendre and 2,048-point midpoint checks agree on the crossover to better than 0.001 in exponent.
- In the idealized exactly edge-on inner-orbit case, there is a structural degeneracy. Under isotropy x is uniform; a selection curve proportional to I₀(κ√(1 − x²)), scaled so its maximum is one, gives exactly the x density of the unselected aligned model. This explains why independent survey completeness or an astrometry-first sample matters. The tabulated power-law tests are illustrative, not a measured selection curve.
- This does not dispute any individual measured misalignment. It measures how one population comparison responds to a specified sampling law. It does not identify a migration mechanism and is not an independent peer-reviewed result.

Run `python selection.py` with Python 3, NumPy and SciPy. No credentials or network access are needed for the check. `getfit.py` records the source TAP query if a fresh public catalog snapshot is wanted.
