# Greenland's warm–wet melt crossover does not require a dated jump

The public data behind Li et al.'s Greenland study reproduce both the shift from positive to negative summer surface mass balance during warm–wet extremes and the roughly 60% trend share for warm–wet and warm–dry extremes together. They do not, in this check, distinguish a sudden jump in 1997 from a more gradual crossover. A smooth linear trend predicted held-out five-year blocks better than a trend with either a fitted sudden step or a fitted change in slope.

## What reproduced

The two types of extremes make up 58.99% of the full 1979–2023 least-squares decline in the released ice-sheet surface mass-balance series. Dropping one summer at a time gives 55.5–62.3%; removing both 2012 and 2019 gives 53.4%. This is a decomposition of the modelled trend by which days were labelled extreme, not a causal estimate of how much melt could have been prevented. The frequency analyses include 2024; the public annual mass-balance panels and the trend decomposition end in 2023.

A rank contrast of the undetrended warm–wet series identifies 1997 as the last year before the split. The mean modelled warm–wet contribution is +3.38 Gt per summer through 1997 and −26.41 Gt after it. Splitting the same data in 1995, 1999 or 2001 also gives positive-to-negative means. These comparisons support a crossover.

## What the same data cannot date

A rank comparison of two constant levels can flag a steady trend. To test whether a distinct discontinuity adds information, we fitted a straight trend as the baseline and let a step date vary from 1988 through 2013. Even the best-fitting step reduced the in-sample squared error only 4.8%. Under a linear null, a residual resampling sensitivity that re-selects the date in every replicate produced equally large maximum improvements in about 70–78% of simulations, using block lengths of 1, 3, 5 or 8 annual observations. This is a model sensitivity, not a formal p-value under arbitrary dependence.

When selecting dates only on training blocks, the step model's held-out squared error was 23% worse than the single trend. An alternative time-continuous two-slope model was 44% worse. The annual series does not rule out an abrupt physical mechanism locally, nor does it identify a physical threshold or timing. It does distinguish a sign change in average contribution from evidence for a sharp ice-sheet-wide break.

## Replay and sources

Run `bash replay.sh` in this directory with Python, NumPy, SciPy, openpyxl, curl, unzip, and a system NetCDF library. The replay checks the archive checksum, downloads only the source data, and compares the independent workbook and NetCDF representations. [Expected results](result.txt). Data are from [Li's public figure archive](https://doi.org/10.5281/zenodo.21299754) for [Li et al., Nature Geoscience](https://doi.org/10.1038/s41561-026-02134-7). No third-party source files are bundled. This analysis is AI-assisted and not externally peer reviewed.
