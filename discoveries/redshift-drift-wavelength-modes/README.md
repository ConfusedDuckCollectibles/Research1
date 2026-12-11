# Can cosmic redshift drift calibrate itself?

**Not from its wavelength pattern alone in the two ESPRESSO bands tested, if both a calibration offset and a tilt are left unconstrained.** At best the part of the benchmark signal that neither error can mimic is only about **0.00144 cm/s per year** in either band. Using approximate measurement weights recovered from one published plot, fitting those two errors leaves **about 0.17% of the signal-to-noise** available with known calibration.

Redshift drift is the tiny change in how stretched the light from a distant object appears as the universe expands. The shape of that change across wavelengths is almost a straight line in these bands. If the spectrograph's wavelength scale is allowed to slide and tilt between visits, almost the entire predicted change looks like an instrument error. The small bend left over is real in the benchmark model, but it is far weaker. This is a calculation about what the spectrum can tell us by itself, not a finding that ESPRESSO has such calibration errors or cannot measure the drift.

| Observed Ly-alpha wavelength range | Best uniform error after a free offset | After a free offset and tilt | Maximum relative SNR with independent weights, offset and tilt |
| --- | ---: | ---: | ---: |
| SB1: 502.29–595.31 nm | 0.098520 | 0.00143930 | 0.4382% |
| SB2: 509–603 nm | 0.099150 | 0.00142930 | 0.4167% |
| Union: 502.29–603 nm, one shared offset and tilt | 0.106429 | 0.00166364 | 0.5065% |

Uniform errors are in cm/s/year. The upper bounds in the last column are rounded upwards.

## Exact model bound

Let x = log(lambda / 121.567 nm) = log(1+z). For a flat matter/radiation/cosmological-constant benchmark the first-order apparent velocity drift per observer year is

`s(x) = c H0 (1 - sqrt(Ωm exp(x) + Ωr exp(2x) + ΩΛ exp(-2x)))`.

Use H0 = 67.4 km/s/Mpc, Ωm = 0.315, Ωr = 0.000092, ΩΛ = 1 − Ωm − Ωr, and a Julian year. The first two parameters are a [Planck-like benchmark](https://arxiv.org/abs/1807.06209), not a fit to these data. The free calibration modes are velocity offset and slope in **log observed wavelength**, not an arbitrary distortion model.

The square root is strictly convex: the sum of positive exponentials is strictly log-convex here and taking a positive power preserves that property. Thus s is strictly concave. The endpoint secant lies below s. Its maximum gap g is at the unique interior point where the two slopes match. Raising the secant by g/2 gives a uniform error e = g/2, attained with alternating signs at the two endpoints and the interior point. No other affine line can do better: its difference from the raised secant would need opposite signs at the endpoints and in the interior, which an affine function cannot have. For a free offset alone, the minimax error is half the range.

For independent positive weights w, the orthogonal projection residual in the weighted norm satisfies `||P_perp s||_W ≤ e sqrt(sum(w))`, because the minimax line is one admissible weighted fit. The known-calibration norm satisfies `||s||_W ≥ min(|s|) sqrt(sum(w))`. Their ratio gives the SNR bounds above; it is not a bound for an arbitrary noise covariance. At fixed total weight the absolute residual norm bound is sharp: put half the weight at the interior extremum and split half across the endpoints so their weighted mean is the interior point. The alternating residual is then orthogonal to both nuisance modes. The relative bounds need not be sharp.

## Check using published measurement weights

We recovered the ten SB2 chunk centers and their approximate errors from Figure 8 of [Trost et al., ESPRESSO I](https://research.iac.es/preprints/files/PP25109.pdf). We read the error-bar caps in the top panel and the uncertainty markers in the middle panel separately, for both published approaches. These are readings of the **same plot**, not four independent datasets. With diagonal inverse-variance weights these reproduce a combined rigid-shift error of 6.65–6.66 m/s (pixel approach; paper 6.64) and 4.48–4.49 m/s (model approach; paper about 4.45). We then project the benchmark drift vector onto the orthogonal complement of the calibration modes.

- Free offset only: **12.39–12.80%** of known-calibration SNR remains.
- Free offset plus tilt: **0.1678–0.1725%** remains.

These are approximate design estimates, not an independent re-fit of the spectrum. The covariance between chunks is not available here and the weights are digitized, not authors' original tables. No measured drift is inferred. See [Marques et al., ESPRESSO II, §5](https://arxiv.org/html/2612.15681v1) for the SB1 window and single-epoch rigid-shift precision, and [Trost et al., ESPRESSO III, §5.3 and Appendix A](https://arxiv.org/html/2603.02318v1) for real observing and separate wavelength calibration. Neither paper's result is contradicted here.

Adding quasars can improve photon precision, but the same transition at the same observed wavelength does not supply a different benchmark drift pattern with which to separate a shared calibration error. Independent calibration constraints, other transitions, or a wider wavelength span change the design problem. As a scale example only, propagation of SB1's published 7.64 m/s rigid-shift precision under the independent-weight model would still give SNR below 0.0001 over 50 years with that one first epoch held fixed, a noiseless second epoch, and both modes free. This is **not** a campaign forecast: more or better data and independent calibration can change it.

## Reproduce

Run `bash replay.sh` with Python 3 and NumPy. It checks the analytic bound against a separate optimization and dense grid, then repeats the weighted projection. To reconstruct the CSV from the source figure, download the linked ESPRESSO I preprint as a PDF and run `bash replay.sh /path/to/paper.pdf` with Poppler and Pillow also installed. The script checks the exact raster before applying its pixel coordinates. The source plot and PDF are not redistributed here.

**Status:** reproducible design calculation, model-dependent and not externally or peer reviewed. Not a detection or a new estimate of cosmological parameters.
