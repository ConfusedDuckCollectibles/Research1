# Long droughts need a null that preserves their duration

**A statistical stress test and observational proxy, not a rerun of the published drought network.** Duhaylungsod et al. used overlapping 52-week drought indices and compared observed regional overlaps against independently shuffled weeks. We tested the exchangeability assumption in their [Section 3.1](https://doi.org/10.1029/2026EF009015). Under one independent simulated model, the advertised 99th-percentile rule flagged **23.4%** of pairs after 52-week smoothing. A separate precipitation-only proxy gave **20–28** links with duration-preserving shifts versus **137–154** under complete time shuffling.

## Controlled null

For two independent Gaussian innovation series, sum the previous w weeks and label the lowest 218 of 2,184 observations per series as drought. The full permutation null is exactly hypergeometric conditional on the two marginal totals. The 99th-percentile overlap is 32; the stated rule rejects at 33 or more. Independent circular shifts of one series keep each drought run intact. In 4,096 simulated pairs per setting:

| Window | Flagged by shuffling individual weeks | Flagged by circular shifts |
|---|---:|---:|
| 1 week | 0.8–1.0% | 0.8% |
| 13 weeks | 10.5–10.9% | 0.9% |
| 26 weeks | 16.6–16.7% | 0.9–1.1% |
| 52 weeks | 23.4% in both replays | 0.7–0.8% |

Ranges are two random-number engines, not confidence intervals; the displayed percentages are rounded. A separate exact block calculation illustrates the same mechanism without simulation: in 42 independent year-long blocks, choose four drought years independently for each region. The weekly permutation cutoff is 30, so any shared year triggers it. A shared year occurs with probability 1−C(38,4)/C(42,4)=34.05%. The block construction is illustrative, not an estimate of the paper's error rate. The expected mean of resampled complete weekly rows equals the observed overlap; that resampling does not repair a null that destroys runs.

## Observation-based check

We used NOAA PSL's [GPCP monthly precipitation](https://psl.noaa.gov/data/gridded/data.gpcp.html) for 1982–2023 with a 12-month moving sum, 44 [AR6 reference regions](https://doi.org/10.5194/essd-12-2959-2020), a Natural Earth land mask, and latitude-weighted area. We thresholded calendar-month standardized precipitation at −1 and −2, using either normal scores or a rank transform, then marked months whose regional affected footprint exceeded the 90th percentile. This is not the original 52-week water-balance index: it omits evapotranspiration, uses monthly sampling and a coarser grid, and does not reproduce the paper's pooled LMF quartile filter. We compared 1% pairwise screens with identical drought labels in each row.

| Standardization / threshold | Shuffled-month links | Circular-shift links |
|---|---:|---:|
| Standard scores / −1 | 149 | 20 |
| Standard scores / −2 | 137 | 28 |
| Rank-normal scores / −1 | 154 | 22 |
| Rank-normal scores / −2 | 148 | 25 |

All shift-based links also passed the shuffled-month gate. The code cross-checks FFT overlap calculations against direct rotations at every pair near the shift significance cutoff. Shifts assume the time origin is exchangeable; trends and residual seasonality can still affect that test. The code also checks whole-year shifts at a 5% threshold, because only 42 such shifts are available.

As a selection check, we learned the network and 90th-percentile footprint thresholds from **1996–2009**, then separately scored the two held-out 14-year intervals. The share of drought region-months with a simultaneously dry learned neighbor increased in all four settings with the shuffled-month graph. With the shift graph it increased for two and decreased for two. The held-out blocks share a calendar-month precipitation normalization convention based on the entire record, and only two or three links enter the shift graph. This is a sensitivity check, not a confidence interval or a verdict on the direction of the real trend.

## Scope and replay

The published paper explicitly discusses methodological sensitivity. We tested the complete-shuffle null described in its main methods; the supplemental PDF could not be fetched in this replay, so we do not say an autocorrelation-aware sensitivity check is absent. These results show that longer events alone can materially change the nominal edge test, and that a held-out comparison can depend on the graph learned from the null. They do **not** establish what proportion of the published edges would survive a rerun with the actual regional weekly masks, or whether shared physical causes have strengthened. On the original masks a useful next test would preserve event duration, compare matched periods using a fixed graph and changing regional drought prevalence, and quantify sensitivity to seasonality and time trends. Existing methodological work already discusses autocorrelation pitfalls in [climate networks](https://doi.org/10.1175/JCLI-D-22-0549.1).

Use Python 3 with NumPy, SciPy and GDAL bindings. Data acknowledgment: NOAA Physical Sciences Laboratory, Boulder, Colorado. Inputs used:

- `gpcp.nc`: [NOAA archive](https://psl.noaa.gov/thredds/fileServer/Datasets/gpcp/precip.mon.mean.nc), SHA-256 `f82d867432102665f9203ba01ef367c68463a37b81c23917f940dd1d8ccb8027`. This live file can be appended or revised.
- `regions.zip`: [IPCC Atlas v4 boundaries](https://raw.githubusercontent.com/IPCC-WG1/Atlas/main/reference-regions/IPCC-WGI-reference-regions-v4_shapefile.zip), SHA-256 `008a25fdccc2ebd279232e171b9b0f08ea01ea8a10ed2b40718f3cc9e61a9009`. Unzip to `rx/`.
- `land.zip`: [Natural Earth 1:110m land](https://naturalearth.s3.amazonaws.com/110m_physical/ne_110m_land.zip), SHA-256 `1926c621afd6ac67c3f36639bb1236134a48d82226dc675d3e3df53d02d2a3de`. Unzip to `land/`.

Run `python3 null.py`, `python3 obs.py` and `python3 holdout.py`. Independent audit, not peer reviewed.
