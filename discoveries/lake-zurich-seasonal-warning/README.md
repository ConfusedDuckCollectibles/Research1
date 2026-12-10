# An annual cycle in the Lake Zurich early-warning signal

The released analysis detects a strong oscillation around the reported 1996 Lake Zurich food-web change. In our replay its period was almost exactly **12 months**. Subtracting the normal seasonal cycle weakened the apparent warning. A system with constant internal stability and an imposed annual cycle produced a similar signal. The reported lake change may be real; this particular signal does not by itself identify the type of tipping point or demonstrate an advance warning.

## What we checked

We replayed the Lake Zurich inputs and settings in [Garain et al.'s Figure 4 script](https://github.com/koushikgarain/MM-DEV/blob/fc6602137216bb972dcdb730e9bf01de33aabeea/Figure_4_2.R) for their [December 2026 Nature Communications article](https://doi.org/10.1038/s41467-026-79852-4). The script excerpts January 1978–December 2019, excludes non-plankton columns, drops four incomplete months, and estimates local dynamics with 70 observations per window. It scales and learns the manifold from all 500 complete records before computing the moving-window estimates. Thus the point plotted for June 1996 uses manifold coordinates learned with 282 observations beyond June 1996, even though the last 70 observations used for its local regression end in June.

We implemented the relevant numerical steps independently in Python: symmetrized five-neighbor geodesics, classical scaling to three axes, nine lags of the first axis, and an S-map with the published settings. Dijkstra and Floyd–Warshall geodesics, two eigensolvers for the embedding, and NumPy and SciPy least-squares backends agree on the scores below. We used the coefficient layout of the stated [rEDM 1.2.3 implementation](https://github.com/cran/rEDM/blob/1.2.3/src/block_lnlp.cpp#L178-L198), which puts the intercept last. This is a replay of the authors' code path, not a pixel-based transcription or a rerun in R.

## June 1996 sensitivity

The score is the mean of the magnitudes of the largest-magnitude local eigenvalues. An annual mode here has a phase-derived period between 11.5 and 12.5 observation steps, approximately months. Each row recomputes the manifold after the indicated adjustment. The month-of-year adjustment is made separately for every plankton series. For the past-only column, the adjustment and manifold use only observations available by the stated month; the authors' settings are still fixed with hindsight.

| Preprocessing | Score, full-record embedding | Score, past-only embedding | Annual modes, full / past |
|---|---:|---:|---:|
| None | 0.9788 | 0.9705 | 65 / 64 of 70 |
| Subtract month-of-year mean | 0.8631 | 0.9040 | 2 / 0 of 70 |
| Subtract month-of-year median | 0.9382 | 0.8587 | 0 / 0 of 70 |
| Remove one fitted annual sine and cosine | 0.9334 | 0.8757 | 0 / 0 of 70 |

Without adjustment the median local period was 11.87 months using the full record and 12.00 using the past-only embedding. Linearly interpolating the four missing months as a separate sensitivity did not restore the warning after calendar adjustment: 0.9815 to 0.8385 with the full record and 0.9780 to 0.9049 with the past-only fit. The raw past-only score was already at least 0.975 in **55 of 83** observed months during 1988–1994. That comparison uses an illustrative threshold near the June 1996 score, not a prospective alarm rule or a false-alarm-rate estimate. Some changes in the food web may have happened earlier.

## A control with no tipping point

We held the true one-step perturbation multiplier at 0.4 in a 13-variable model. Changing its imposed seasonal mean cannot make a perturbation grow: when two trajectories receive the same forcing and shocks, their difference shrinks by 60% each step. With no annual input, the median estimated score across ten fixed seeds was 0.897 and none reached 0.975. Adding an annual input, without changing internal stability, raised the median to 0.983 and eight of ten reached 0.975.

The exact two-dimensional limiting example gives the same intuition. A stable map with an external input chosen to trace an annual sine and cosine has a forced trajectory that looks like a 30-degree rotation each month. Regressing that trajectory alone recovers eigenvalues with modulus one and a 12-month period, even though a perturbation under the same external input still shrinks by 60% per month. This demonstrates non-uniqueness of the inference, not that the lake has this particular model.

## What remains open

Subtracting a calendar mean can remove real ecology as well as externally forced seasonality. The audit does not rule out an intrinsic oscillator, the reported change in the lake, or useful warnings in the paper's other examples. Lake Zurich phytoplankton's seasonal variability was [documented independently](https://doi.org/10.1046/j.1365-2426.2003.01167.x), and [a separate analysis with a measured nutrient driver](https://doi.org/10.1073/pnas.2416637122) found evidence for an earlier change in a specific plankton group. Neither is a test of the 1996 classification here. A stronger test would hold out years or lakes, include calendar phase and measured forcing explicitly, and report both missed events and nuisance alarms at a preset threshold.

## Reproduce

Requires Python, NumPy and SciPy. Download the authors' CSV from its pinned commit:

```sh
curl -fsSLo lake_zurich.csv https://raw.githubusercontent.com/koushikgarain/MM-DEV/fc6602137216bb972dcdb730e9bf01de33aabeea/Data/lake_zurich.csv
OPENBLAS_NUM_THREADS=1 python replay.py lake_zurich.csv
```

The script checks the source SHA-256, compares computational implementations, and repeats the seasonal and fixed-stability controls. No third-party data or code is redistributed. This AI-assisted research note has not been independently peer reviewed.
