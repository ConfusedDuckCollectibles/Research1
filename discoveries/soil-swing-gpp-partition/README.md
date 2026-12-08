# Where the soil-moisture swing penalty comes from

A replay of the processed public grids for [Yang and Zhao, Nature Climate Change (2026)](https://doi.org/10.1038/s41558-026-02819-2) recovers **240.41 TgC per year** in net modeled gross-primary-productivity losses and **34.19 TgC per year** of that amount attributed to the compound adjustment. The global share is **14.22%**. It is not the same everywhere: the adjustment is **10.52%** of the net loss within 23.5° of the equator, but **22.96%** outside those latitudes.

| Region | Whole-event net change | Compound adjustment | Adjustment as share of loss |
|---|---:|---:|---:|
| Global | −240.41 | −34.19 | 14.22% |
| Within 23.5° of the equator | −168.88 | −17.76 | 10.52% |
| Outside 23.5° | −71.53 | −16.43 | 22.96% |

Units: TgC per year, from the archived Figure 3 and Figure 4 panels for 2001–2021. The compound adjustment is already part of the whole-event total; it is not another loss to add. In the compound panels, summing over direction and grid cell, losses totaling **87.02 TgC per year** are offset by gains totaling **52.83 TgC per year** (60.7% offset). The negative global net does not mean the adjustment is negative at every grid cell. The drought stages contribute **68.83%** of the whole-event net loss, the swing stages **9.82%**, and wet stages **21.35%**. This is cumulative accounting, not a comparison of the loss *per day* in those stages.

## A boundary case in the released event detector

The [authors’ archive](https://doi.org/10.5281/zenodo.24448228) also includes a MATLAB pairing helper. It first finds qualifying dry days that have a wet day within the transition limit, then retains only the last dry day in any chain of candidates whose successive gaps are no more than that same limit. This can merge different dry stages, even with a complete reverse swing in between.

A deterministic fixture uses dry runs on days 1–15 and 31–45, wet runs on days 16–30 and 46–60, and a 20-day transition limit. Boundary-by-boundary pairing identifies dry-to-wet transitions 15→16 and 45→46 and a wet-to-dry transition 30→31. A replay of the public helper's indexing and grouping retains only 45→46 for dry-to-wet while preserving the reverse. The qualifying dry-day list jumps from day 15 to day 31, a 16-day gap, even though the two actual dry-to-wet boundaries are 30 days apart. This is a property of the released grouping rule, not evidence of its frequency in the underlying record or an assertion that a different event definition is correct. We did not regenerate the global event inventories or the synthetic controls.

## Replay and scope

Download the [authors’ Zenodo zip](https://zenodo.org/records/24448228), verify MD5 `63471f1b53312eee874da820dbba8bf4`, and unzip into the working directory. Then run:

```sh
python3 audit.py Rapid_soil_moisture_swings/data --stages
python3 audit.py Rapid_soil_moisture_swings/data --excel-reader  # optional: openpyxl
python3 pair_fixture.py Rapid_soil_moisture_swings
```

Figures 3d/3h give whole-event changes (workbook units of 0.01 TgC/year per grid cell); Figures 4a/4b give compound changes (0.001 TgC/year per grid cell). These are amounts per cell, so no additional latitude weighting was applied. The denominators use each whole-event panel's published mask and the numerators use the compound panels' slightly different masks. These are **ratios of regional published totals**, not ratios over a common complete-case mask or a causal finding about latitude. The exact decimal cell sums agree between independent workbook readers. The check does not estimate new uncertainty from the underlying ensembles, infer net ecosystem emissions, or revise the paper's historical attribution. No external peer review of this note is claimed.
