# CRISP’s public uncertainty code reuses the calibration rows

**Finding.** Every row in the archived Tibetan Plateau precipitation model’s uncertainty-calibration split is also in the validation split used to select its model settings. The archived script implements one split, not the five-fold out-of-fold calibration described in the paper. Its two-sided tail rule also does not by itself guarantee 90% coverage: even perfectly specified starting quantiles can end up with 80% coverage in a simple test case.

Sources: [Lyu and Yong, *Earth System Science Data* (December 1, 2026), §3.2.3 and Fig. 9](https://doi.org/10.5194/essd-18-9095-2026); [cited code archive](https://doi.org/10.5281/zenodo.19567996); [later archive containing the same script and annual grid backups](https://doi.org/10.5281/zenodo.22045710). The script has the same MD5 in both Zenodo records. This audit distinguishes the released script, the public backup grids, and the paper’s reported validation. It does not establish that the authors used this exact script in the final reported analysis.

## 1. The released split is not independent of tuning

The script creates the tuning-validation set by calling scikit-learn’s unstratified `train_test_split` on the wet rows with a 20% test fraction. Later it calls the same function on the same wet rows, with the same seed, and a 10% test fraction to choose the rows for calibration. Both calls take prefixes of the **same random permutation**. The shorter prefix is contained in the longer regardless of sample size. Thus every calibration target is within the rows whose errors determine the chosen LightGBM settings. The calibration rows are not used for the final direct quantile fit, but they are not independent of hyperparameter selection. This does not estimate the amount or direction of bias in the paper’s reported coverage.

## 2. One 10% tail allowance on each side does not give a 10% total allowance

The archive separately takes the 90th percentile of the lower signed score and of the upper signed score. Even without any split reuse, this allocates approximately 10% error to **each** tail in ideal conditions instead of a total of 10%. For example, if positive precipitation amounts are uniform over 0–100 and the raw 5th and 95th percentiles are exactly 5 and 95, the signed-score rule moves the endpoints inward to **10 and 90**. The code’s nonnegative floor and minimum upper limit need not fix this; neither binds with wet probability 1 and best estimate 50. This is a counterexample to a nominal coverage guarantee, **not a measured 80% coverage rate on the plateau**.

For independently calibrated, exchangeable observations, a two-tail construction can instead allocate no more than 5% per tail with a finite-sample order-statistic correction. A joint-score construction is another option. Either would still need validation after all gating, on data separated by appropriate temporal and spatial blocks.

## 3. What the annual grid backups show

The archive's export sets both interval endpoints to zero whenever the classifier value is below 0.40. This is also exactly the pattern seen in the 2019 and 2022 NetCDF backups. The statistics cover the full archived 200×400 rectangle, not just the geographic plateau boundary; every file has 365 days and 29.2 million finite cell-days.

| Backup | Cell-days with [0,0] | Share of the grid | Of those, classifier value in [.30,.40) |
|---|---:|---:|---:|
| 2019 | 19,599,020 | 67.12% | 1,319,802 |
| 2022 | 20,047,215 | 68.65% | 1,168,193 |

In both years, precisely the below-0.40 cells have [0,0], and the upper limit on every positive best estimate is at least 1.2 times that estimate, to floating-point tolerance, as in the source. These structural checks do not validate the classifier value as a well-calibrated probability. Any strictly positive measured precipitation in a dry-gated cell fails the interval. Thus all-weather coverage may hide poorer coverage among observed wet days: for measurements meeting the wet-event cutoff, interval coverage cannot exceed the classifier’s rate of detecting those events, if evaluated on the same cells and dates.

No withheld precipitation observations or original model bundles were available in these records. The grid audit cannot measure empirical coverage, validate the reported Fig. 9 capture rates, or attribute the gridded values to a particular fitted model.

## Replay

- `python3 code_audit.py` downloads and checks the small cited source file, then replays only the split logic (tested with scikit-learn 1.8.0) and a constructed calibration example using NumPy and scikit-learn. It does not train or execute third-party model code.
- Download `CRISP_2019.nc` and `CRISP_2022.nc` from the [annual backup archive](https://zenodo.org/records/22045710). Run `python3 grid_audit.py CRISP_2019.nc CRISP_2022.nc` with NumPy and a system NetCDF library. The script verifies both file hashes before processing.
