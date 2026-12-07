# Greenland surface melt: the long-term trend replays, the break dates are less secure

[Li et al.](https://www.nature.com/articles/s41561-026-02134-7) report that warm–wet events went from contributing gains to contributing losses in Greenland summer surface mass balance, while the contribution of warm–dry events became more negative. We reproduce those descriptive changes from the [authors’ archive](https://zenodo.org/records/21299754). We also find a mismatch between the published dry-event trend labels and the lines they describe.

## What reproduces

The workbook for [Figure 4](https://www.nature.com/articles/s41561-026-02134-7/figures/4) gives −5.936 Gt/year for the total surface mass-balance trend and −2.434 Gt/year after subtracting both event contributions, exactly matching the labels rounded to two decimals. The ratio of the diagnosed event contribution to total trend is **59.0%**, consistent with the paper’s approximate 60%. This is a decomposition of diagnosed anomalies, not an intervention or a causal estimate of ice loss.

The Figure 1 annual data, Figure 3 annual data and Figure 4 workbook all have the same **45 years, 1979–2023**. The abstract and Figure 1 caption say 1979–2024. We cannot recover 2024 from these released time-series inputs, and we do not infer what any unarchived calculation included.

## A label mismatch in Figure 3b

The [published Figure 3](https://www.nature.com/articles/s41561-026-02134-7/figures/3) marks 2001 as the first year of the latter dry-event segment. The supplied notebook fits its lines directly to the plotted annual data, but reads the annotation from separate NetCDF attributes. Recomputing the notebook’s declared split gives:

| Warm–dry slope (Gt/year) | Published label | Fit to the released series |
|---|---:|---:|
| Before 2001 | −0.41 | −0.11 |
| 2001 onward | −1.38 | −1.82 |
| Change in slope | −0.97 | −1.71 |

The warm–wet labels, and both sets of pre/post period means, do match the archive. The mismatch does not reverse the decline.

## A sign shift is not necessarily a sudden break

The ordinary Pettitt rank test reproduces the marked 1997 and 2001 dates as the last years on the first side of its strongest splits. This test compares against no level change under its usual no-trend null. The plotting notebook treats the same dates as the first year of the latter segment; moving that boundary by one year does not change the descriptive conclusion.

We ask a different question: does a discrete break improve on a gradual linear trend? We scan candidate split years with at least eight observations on each side. In a trend-plus-level-step test, block wild bootstrap scan-adjusted p-values are about 0.79–0.90 for warm–wet and 0.22–0.42 for warm–dry contributions. Allowing both intercept and slope to change, an independent circular-residual moving-block check gives about 0.11–0.16 and 0.12–0.18, respectively. These sensitivity checks do not distinguish a sudden break from gradual change. They do not disprove the underlying warm–wet sign reversal or test the authors’ physical explanation.

## Reproduce

Use Python with NumPy, SciPy, openpyxl and h5py. Run `bash fetch-data.sh` for the checksummed authors’ archive, then:

```sh
python fig3-label-check.py
python audit.py
python step-check.py
```

The figures are linked to the publisher rather than reproduced here. Neither the authors’ notebooks nor any external plotting code are executed by the replay.
