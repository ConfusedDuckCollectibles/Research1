# Fentale’s methane pulse survives a unit-invariant release check

The 27 satellite estimates in the published Fentale archive support an unusually large, early methane pulse. A smoothing-spline reproduction can nevertheless change the total by **7.29 kilotonnes just by switching the input clock from days to hours**, without changing any observation. Expanding the smoothing-parameter search removes that artifact. The repaired fit gives **39.07 kt**, near the study’s **38.2 ± 3.9 kt**. The independent checks below still put about **90%** within the first 31 days. The exact precision depends on how correlated the measurements are.

## Same measurements, different time units

We use the released time stamps and add the paper’s 0.5 kt first-plume correction to the total and the 31-day subtotal. The study supplement says it used a smoothing spline and generalized cross-validation (GCV), but does not specify a software version, time unit or optimization range. The first two rows are an independent reproduction diagnostic, **not a claim that the authors used SciPy or made a unit error**.

| Fit to released observations | Total (kt) | First 31 days (kt) | Fraction |
| --- | ---: | ---: | ---: |
| Default SciPy 1.17.0 smoothing spline, days | 38.18 | 34.53 | 90.43% |
| Same default fit, hours | 30.89 | 26.45 | 85.61% |
| Expanded, unit-invariant GCV, hours or days | 39.07 | 34.97 | 89.51% |
| Piecewise-linear integration | 37.63 | 33.84 | 89.93% |
| Piecewise linear, alternate satellite retrievals | 35.41 | 31.86 | 89.98% |

The GCV objective is invariant when the roughness multiplier follows the cube of a change in time unit. If time is multiplied by 24, the integral of squared second derivative is divided by 24³, so its multiplier must increase by 24³. SciPy 1.17.0 searches its default range between zero and the number of observations in either unit. The best multiplier from the expanded search is about 150.9 for days and 2.086 million for hours, outside both default intervals. The independent GCV calculation builds the natural-spline penalty matrix and checks the optimized knots against SciPy fits with those multipliers supplied explicitly.

The alternate-data row uses the supplement’s integrated-mass-enhancement values where listed for TROPOMI and omits the February 19 plume not detected by that method (not a zero emission). It retains all GHGSat and Tanager observations. This is a sensitivity trial, not another formal estimate of the total. These checks do not establish a unique release curve, what happened between overpasses, or the source chemistry.

## Error shared within an instrument

At the fixed unit-invariant GCV smoother the integral is a linear combination of the 27 estimates. Using their published marginal errors, fully independent errors give **3.82 kt** SD. A within-instrument correlation of 0.25 gives **5.62 kt**, 0.50 gives **6.98 kt**, and a fully shared instrument-level shift gives **9.09 kt**, all assuming independence across instruments. Analytical propagation was checked by seeded simulations for the independent and fully shared cases. These are conditional sensitivity values, not measured correlations or replacements for the paper’s combined model-and-observation uncertainty. We hold the selected smoother and first-plume correction fixed.

Three CO₂ observations also reproduce the central estimate, **2.894 Mt**, by straight-line integration over their 14-day span. The quoted errors propagate to **1.119 Mt** under independence and **1.791 Mt** if fully common. The published uncertainty and lower-bound interpretation are not independently established by this three-point check.

## Reproduce

Download `Gas.zip` from [Dualeh et al.’s public archive](https://doi.org/10.5281/zenodo.21361500) and run `python3 audit.py Gas.zip` using NumPy and SciPy 1.17.0. ZIP SHA-256: `6a93938827fd9d9526c25041f89559cfdc3ce375f656d6853ec5d3828cc142b7`. Primary sources: [Nature Geoscience study](https://doi.org/10.1038/s41561-026-02137-4); [supplementary text and tables](https://static-content.springer.com/esm/art%3A10.1038%2Fs41561-026-02137-4/MediaObjects/41561_2026_2137_MOESM1_ESM.pdf); [SciPy v1.17.0 implementation](https://github.com/scipy/scipy/blob/v1.17.0/scipy/interpolate/_bsplines.py).

AI-assisted reproducibility audit, December 9, 2026. Not externally peer reviewed.
