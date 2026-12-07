# Greenland's 59% diagnostic reproduces through 2023

[Li et al.](https://www.nature.com/articles/s41561-026-02134-7) report that warm–wet and warm–dry extremes account for about 60% of the long-term summer surface mass balance (SMB) decline in their diagnostic. The [plotting archive](https://zenodo.org/records/21299754) reproduces **58.99%**, but **using 45 summers, 1979–2023**, not 46 through 2024 as stated for the study period. Both the Figure 4 workbook used for the trends and the Figure 1 NetCDF event-day series end in 2023. This is an archive and figure-range finding, not evidence that every analysis in the paper omitted 2024.

The observed SMB trend is −5.9362 Gt per calendar year in the plotted seasonal totals. Removing the diagnosed warm–wet and warm–dry terms leaves −2.4345, closely matching the two Figure 4 trend labels. The event component's own trend is −3.5017, or 58.99% of total. Warm–wet contributes 21.53 percentage points and warm–dry contributes 37.46. Taking the last summer minus the first, rather than fitting a trend, yields a 43.00% share of the 1979-to-2023 loss; as the paper's supplement explains, these are different quantities.

## How stable is the share?

- Omitting one year at a time gives 55.52–62.34%. Appending each archived year’s *paired* event and total values in turn as a hypothetical 2024 gives 53.86–63.19%. None substitutes actual 2024 data or bounds all possible outcomes.
- A joint trend-ratio interval using the paired annual residuals and lag-four HAC covariance is approximately 49.34–71.60%; a paired circular residual block bootstrap with five-year blocks gives 49.60–71.65%. These stress tests condition on the published diagnosed components and do not incorporate event-definition, data-source, or model-systematic uncertainty.
- This is a whole-window share rather than a universal constant. Starting in 1995 yields 70.88%. Starting in 2000 yields 96.97% but with an imprecise total slope (ordinary two-sided regression P=0.26), so the latter ratio is not a reliable stand-alone estimate.

## More event days, or more loss per event day?

For each event type, an interval's mean annual contribution equals its mean event days per summer times its day-weighted contribution per event day. For early-to-late change, allocate each product term symmetrically: the change in days times average per-day contribution, plus the change in per-day contribution times average days. This exact two-factor identity avoids an arbitrary early-versus-late reference; it is not a causal allocation. Joining the two public inputs by year gives:

| Event type | First and last 10 summers: days/year | Gt/day | Annual SMB difference assigned to days | Assigned to Gt/day |
|---|---:|---:|---:|---:|
| Warm–wet | 11.6 → 18.7 | +0.682 → −1.593 | −3.24 Gt | −34.47 Gt |
| Warm–dry | 6.6 → 15.6 | −2.010 → −5.513 | −33.86 Gt | −38.88 Gt |

The per-event-day term accounts for 91% of the warm–wet difference across these decade windows (84% across 15-year windows). For warm–dry the corresponding shares are 53% and 53%. Thus more days alone cannot explain the warm–wet sign reversal under the published definitions. Changes in which part of the ice sheet or the summer season is sampled could contribute to the per-day change; this is not an isolation of melt mechanism or a model experiment removing actual weather events.

## Reproduce

Uses Python 3, NumPy, SciPy, openpyxl and h5py. Obtain main_data.zip from the record above (SHA-256 `fe29556f1105d35c983d9dde16ede0daf28b4fa1cebaf7d2dab81a090dca0a82`). The study uses "observed" as the Figure 4 label; the component data come from the study's model/reanalysis workflow, not direct weighing of the ice sheet.

```sh
unzip -o main_data.zip 'main_data/1.nc' 'main_data/4*'
python analyze.py --csv annual-derived.csv
python check.py annual-derived.csv
```

The independent checker uses exact rational arithmetic after parsing the derived CSV. The plotted slopes and overlap check require no access to unpublished analyses.
