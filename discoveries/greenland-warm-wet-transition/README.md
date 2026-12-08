# Greenland’s warm, wet extremes: a reversal without a resolved break date

**The early-to-late reversal reproduces. The released annual series does not distinguish a sudden change from a gradual decline.** This is a reanalysis of the authors’ public figure inputs, not an independent reconstruction of Greenland’s daily weather or ice-sheet surface mass balance (SMB).

[Li et al., Nature Geoscience (2026)](https://doi.org/10.1038/s41561-026-02134-7) report that unusually warm, wet summer days went from adding mass to losing mass on net, while warm, dry extremes increasingly removed mass. Their public plotting data give the following independent checks:

- Through 1997 versus afterward, the average annual warm–wet contribution changed from **+3.38 to −26.41 Gt per summer**. A symmetric accounting of this early-to-late difference assigns **−26.03 Gt per summer** to the change in mean contribution per event day and **−3.76 Gt per summer** to frequency. These are descriptive terms, not separate physical causes. Earlier and later values per warm–wet day were +0.30 and −1.49 Gt respectively.
- The published ~60% attribution is reproduced as arithmetic: the linear trend in the sum of the wet and dry contributions is **58.99%** of the trend in total summer SMB. Leaving out any one year gives **55.52% to 62.34%**. The authors’ plotted counterfactual subtracts those contributions; it is not an independent simulation of a world without extreme events.
- A rank-based Pettitt test on the raw warm–wet series finds **1997** (approximate p = .0032), consistent with the paper. But that test looks for a location shift against no time trend, so a smooth decline can also trigger it. Against a fitted linear trend, scanning for one additional jump or slope change from 1988 through 2013 gives warm–wet residual-bootstrap p-values of **.73 to .82** over resampling blocks of 1, 3, 5 and 8 years. The warm–dry series also does not strongly distinguish a break under this test (**.30 to .38**). These are model diagnostics, not probabilities that a break occurred or a calibrated date interval.
- For warm–wet contributions, a linear trend predicted omitted contiguous blocks better than a quadratic, a two-level step, a linear trend plus one jump, or a linear trend plus one hinge, for validation block sizes 3, 5 and 9 years. Cut selection happens separately on each training subset, and the same held-out years are used for all models. The linear model’s RMSE was 29.5–30.4 Gt per summer; no result rules out a nonlinear process. The warm–dry model ranking was mixed.

## Replay

Python with NumPy, SciPy, pandas and openpyxl, plus the system NetCDF C shared library. From this folder:

```sh
curl -fL https://zenodo.org/api/records/21299754/files/main_data.zip/content -o main_data.zip
echo 'ce556f9d4f00b7197bf7583771112d53  main_data.zip' | md5sum -c
unzip -o main_data.zip
python test.py
OPENBLAS_NUM_THREADS=1 python shape.py
```

Source: [authors’ Zenodo release v1](https://zenodo.org/records/21299754), `main_data.zip` (annual event counts in `1.nc`, event SMB sums in `fig3_data_wwe.nc`, trend inputs in `4_SMB_extreme_events_results(1).xlsx`). The matched annual arrays cover **1979–2023**, 45 rows, although the paper labels the broader study period 1979–2024. No 2024 value was invented; this does not establish what went into other analyses. NetCDF and workbook event contributions are cross-checked. Independently computed covariance and regression slopes agree, as do projected and directly refitted change-model improvements. The bootstrap refits the smooth component implicitly via residualized jump and hinge regressors, accounts for searching all allowed dates and both change shapes, and keeps contiguous residual blocks where specified. It does not account for spatial uncertainty, upstream model error, or all forms of nonstationary residuals. Comparisons use the public processed series only. No external peer review of this note.
