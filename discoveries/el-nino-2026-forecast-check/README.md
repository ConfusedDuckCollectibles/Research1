# How the late-2026 El Niño and temperature forecast look in the available data

A [December 7 study by Tsuchida et al.](https://doi.org/10.1038/s41612-026-01598-z) initialized a coupled 20-member experiment on August 1, 2026. It put late-2026/early-2027 Niño3.4 above +3 °C, calendar-year 2026 global surface air temperature at +1.56 °C above preindustrial, and 2027 at +1.67 °C. We compared the first available months with independent agency products and made an expanding-window historical benchmark for the unfinished 2026 calendar year.

**The strong signal had arrived, but +3 °C in a three-month average is product-dependent.** The NOAA/CPC optimum-interpolation series gives **+3.09 °C** for September–November; NOAA/PSL ERSSTv6 gives **+2.64 °C** for those same months, on the same nominal calendar-month 1991–2020 baseline. Both are the largest September–November values in their own downloaded records through 2026, but only one exceeds +3 °C. The difference is not removed by recomputing the baseline from the absolute SST series.

| Three-month Niño3.4 window | Study model mean, traced approximately | NOAA/CPC OI | Copernicus ERA5 | NOAA/PSL ERSSTv6 |
|---|---:|---:|---:|---:|
| August–October 2026 | +2.87 °C | +2.87 °C | +2.96 °C | +2.44 °C |
| September–November 2026 | +2.98 °C | +3.09 °C | Not available in October export | +2.64 °C |

For the model column, we extract the dark-gray curve in Figure 5a, not its individual ensemble members. Assigning each three-month series to its middle month, the earlier black line aligns best with the first-of-month x coordinate in a grid check against the CPC series (−0.05 month best offset; RMS 0.11 °C). A half-month alignment shift makes the two model reads about +2.93 and +3.06 instead. Values are approximate pixel traces. The gray curve reaches about +3.48 °C in early 2027; no observation of that model peak is yet possible. The [CPC weekly](https://www.cpc.ncep.noaa.gov/data/indices/wksst9120.for) +3.5 °C value centered on December 2 is not itself a three-month average. Neither the +3 °C threshold here nor these anomalies are the NOAA relative Oceanic Niño Index.

## What remains to reach the study's 2026 temperature

The [October Copernicus bulletin's ERA5 series](https://climate.copernicus.eu/surface-air-temperature-october-2026) gives a day-weighted January–October anomaly of **+0.646 °C** against 1991–2020 (equal monthly weights: +0.645). Using the 0.88 °C annual adjustment in that dataset:

- To finish at **+1.56 °C**, November–December must average **+0.849 °C** against 1991–2020. October by itself was +0.904 °C against that baseline.
- To equal the **ERA5 2024 calendar-year record of +1.5994 °C**, November–December must average **+1.085 °C** on the same baseline.
- The bulletin's separate statistical forecast for 2026 is **+1.5579 to +1.6115 °C**. The study's 1.56 lies inside, near the lower end. That is a forecast comparison, not validation of either full-year value.

We also made simple benchmarks based on data that would have been available by the end of October in each year. The response is the day-weighted November–December ERA5 global anomaly. The predictor is the day-weighted August–October ERA5 global anomaly, optionally with the August–October Niño3.4 mean. OLS fits use 1979 onward and train on preceding years only in each expanding-window test from 1999 to 2025.

| October-information benchmark | 2026 full-year equivalent | Held-out RMSE for November–December |
|---|---:|---:|
| Hold August–October warmth fixed | +1.562 °C | 0.066 °C |
| Fit global temperature alone | +1.562 °C | 0.075 °C |
| Add ERA5 Niño3.4 | +1.587 °C | 0.068 °C |
| Add ERSSTv6 Niño3.4 instead | +1.585 °C | 0.067 °C |

Adding the Pacific index raises the 2026 central estimate by roughly 0.02–0.03 °C, but does **not** clearly beat persistence in the historical tests. Both 2026 index values extrapolate beyond their prior August–October range, so the fit is not a reliable extreme-event probability model. Dropping 1982, 1997 and 2015 from the ERA5 two-predictor fit all at once gives +1.587 °C. This is an independent check on scale and timing, not evidence for Atlantic attribution, a finalized 2026 total, or a test of the study's 2027 scenario.

## Replay

The snapshot was checked December 7, 2026. Historical and recent agency observations can be revised. SST indices below are not interchangeable measurements, and the no-November notation for ERA5 refers specifically to the October bulletin snapshot.

```sh
curl -fLsS https://www.nature.com/articles/s41612-026-01598-z.pdf -o paper.pdf
curl -fLsS https://www.cpc.ncep.noaa.gov/data/indices/sstoi.indices -o monthly.txt
curl -fLsS https://www.cpc.ncep.noaa.gov/data/indices/wksst9120.for -o weekly.txt
curl -fLsS https://psl.noaa.gov/data/correlation/nina34.data -o ersst.txt
base=https://climate.copernicus.eu/sites/default/files/2026-11/C3S_Bulletin_temp_202610_
curl -fLsS "${base}Fig8_timeseries_era5_monthly_sst_nino34_DATA.csv" -o era-nino.csv
curl -fLsS "${base}FigSupp1a_timeseries_era5_monthly_2t_anomaly_ref19912020_global_allmonths_DATA.csv" -o era-global.csv
curl -fLsS "${base}FigH1_timeseries_annual_global_surface_temperature_anomalies_ref1850-1900_prediction_DATA.csv" -o c3s-pred.csv
sha256sum -c source-sha256.txt
python3 replay.py
python3 predictor.py
python3 trace.py
python3 independent.py
```

The last two scripts use NumPy; raster tracing also uses PyMuPDF and Pillow. No publisher figures or full source data are redistributed. This work has not been externally peer reviewed.
