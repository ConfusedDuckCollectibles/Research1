# Intense cyclones and sea ice: what changes after storm onset?

**A replay of the archived data supports the positive storm-centered sums in both decades. It does not establish that the response grew between decades or that the full sum was produced after the tracked storms began.**

[Mundi and L'Ecuyer, *Nature Communications* (2026)](https://doi.org/10.1038/s41467-026-76931-4) add up marginal ice-zone area changes around selected intense storms after subtracting a local decade climatology. We replay Figure 4 from 40 sets of the [authors' archived storm census, area masks and NetCDF series](https://github.com/c-mundi/global-ice-area/tree/3d7bdbe3c3e712f88058e1e26d595b821fb2116d) and separate what happens before versus after recorded event onset. All four hemisphere/era arrays match the released monthly bars to within 0.04 km².

| Sum across storm windows (million km²) | 1982–1991 | 2010–2019 |
| --- | ---: | ---: |
| Seven days before recorded start to 14 days after (paper definition) | 21.057 | 26.271 |
| Seven days before start to recorded start, finite paired windows | 14.981 | 9.467 |
| Recorded start to 14 days after, same finite paired windows | 6.077 | 16.804 |

The paired splits use 924 and 1,034 windows. They explain about 71% and 36% of the published sums as change accumulated by day zero, respectively. Day zero here means the calendar day of the archived track's start, not a physical onset in every cell swept by the storm. Pre-start differences can include precursor weather, preceding storms, selection effects (the fixed footprint is chosen using the event period), or other departures from climatology. Zeroing on day zero is a sensitivity check, not a corrected causal estimate.

The selected sample contributing to the published comparison has 935 versus 1,037 windows (including windows with missing endpoint data). The raw increase is 5.214 million km² over ten years. Holding earlier means fixed by hemisphere and calendar month, changed storm counts and seasonal composition explain 3.209 million km² of the arithmetic difference; changes in means within those strata explain 2.005 million km². Reversing the order gives 2.377 and 2.837 million km², respectively. These are descriptive composition calculations, not a causal decomposition.

Keeping both hemispheres together when resampling calendar years, the nominal 95% percentile ranges for the recent-minus-earlier difference are **−1.11 to +2.37 million km² per year** (independent years), **−1.09 to +2.28** (circular two-year blocks), and **−1.04 to +2.31** (three-year blocks). Each original decade's unadjusted total remains positive across each of the separate decade intervals. An exact year-label exchangeability sensitivity gives a two-sided tail of 110,236/184,756 = 0.597. Year labels need not be exchangeable across these decades; this is a diagnostic, not a definitive trend test. The three-year block interval for the alternate day-zero contrast is −0.004 to +2.229 million km² per year.

## Scope and replay

- Units are sums of local storm-window anomalies. Storms and their windows can overlap; this is not a once-counted change in the global ice area, a measure of ice volume, or a controlled world-without-storms estimate.
- The original code pairs census, area and ice records by positional index. Nineteen northern inputs have unequal record counts, including two ice-series lengths shorter than their censuses; the released arrays lack independent event timestamps for reconciliation. The replay preserves the archived position rule and its break on an ice array overrun. Unequal lengths do not alone demonstrate mismatched rows. This is a replay of processed inputs, not raw-satellite validation.
- The year resampling fixes the original month-selection mask, jointly samples both hemispheres, and does not model measurement uncertainty or separate weather from climatic trends. There are only ten years in each window. The article's threshold-sensitivity bars do not measure between-year sampling variability.

Requires Python 3, NumPy and shared libnetcdf. The scripts fetch only the public upstream files at the pinned commit. No upstream code is executed.

```sh
python fetch.py
python replay.py 2> mismatches.txt
python stats.py
python verify.py
```

`stats.py` replays the figure values and runs the sensitivity analyses. `verify.py` checks totals independently using decimal sums and enumerates all whole-year label partitions. See [results](results.txt) and [verification](verification.txt).
