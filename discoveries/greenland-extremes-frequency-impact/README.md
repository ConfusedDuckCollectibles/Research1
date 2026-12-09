# More bad days or worse bad days? Greenland's warm extremes

**Finding.** In the released Greenland surface mass-balance data, a shift in **mass balance per warm–wet day**, not simply more warm–wet days, accounts for 87.4% of the change in their average annual summer contribution across the 1997 break. Using only the nonzero days visible in the daily mass-balance figure gives 85.7%. The same decomposition for warm–dry extremes gives a much more even split between frequency and per-day change.

[Li et al. (2026)](https://doi.org/10.1038/s41561-026-02134-7) report that warm–wet events shifted from mitigating summer surface melt to amplifying it and that warm extremes together account for about 60% of the long-run summer surface mass-balance decline. This check reads the authors' [released figure archive](https://doi.org/10.5281/zenodo.21299754), reproduces the ~60% calculation, and separates event frequency from average event-day impact. It does not recompute event labels from raw weather fields.

| Event type and split | Mean annual contribution before → after (Gt) | Event days per summer before → after | Mean Gt per event day before → after | Annual change from frequency (Gt) | Annual change from per-day balance (Gt) |
|---|---:|---:|---:|---:|---:|
| Warm–wet, 1997 | +3.38 → −26.41 | 11.42 → 17.73 | +0.30 → −1.49 | −3.76 | −26.03 |
| Warm–dry, 2001 | −13.77 → −75.10 | 6.43 → 14.77 | −2.14 → −5.08 | −30.11 | −31.22 |

The split year is included in the pre-period. Moving each split by up to three years and testing both count denominators gives a per-day share of **82–90%** for warm–wet and **45–53%** for warm–dry. The Fig. 4 worksheet spans **1979–2023**, not 2024; Fig. 5's frequency series extends through 2024. The 1979–2023 joint event trend is **−3.50 Gt/year**, versus **−5.94 Gt/year** for total summer surface mass balance, or **59.0%**. Leaving out any one year moved that share to **55.5–62.3%**; omitting 2012 gives 57.6%. These ranges are sensitivity checks, not confidence intervals.

## What was compared

- Figure 1 supplies annual warm–wet and warm–dry event counts. Figure 2 supplies the daily contribution arrays; their annual sums match the Figure 4 worksheet for both types. Figure 2 has zero slots not counted by the nonzero-day check. We do not infer whether each such slot was a genuine zero on a detected event day or an out-of-event placeholder. The primary denominator uses the event-day counts; the nonzero denominator is a separate sensitivity analysis. Figures 1 and 5 agree on shared-year warm–wet counts but differ by one dry day in seven years (listed in `results.txt`); we do not infer the reason.
- In each regime, mean annual contribution is mean event-day count times aggregate Gt per event day. For pre/post values N₀,N₁ and A₀,A₁, the exact change in their product splits into (N₁−N₀)(A₁+A₀)/2 and (A₁−A₀)(N₁+N₀)/2. This is the average of the two possible replacement orders, not an assumption that frequency and daily balance are independent.
- The trend comparison uses ordinary least squares on the Figure 4 worksheet. The two diagnosed event contributions can be subtracted arithmetically from the total; that is not a simulation of Greenland in a climate without extremes. The result does not quantify causal effects of rainfall, temperature, or the changes in circulation, and it is not a net ice-sheet mass or sea-level estimate.

## Replay

Download `main_data.zip` from [Zenodo record 21299754](https://zenodo.org/records/21299754). The replay checks the archive's published checksum. With Python 3, NumPy and the system netCDF C library installed:

```sh
python3 replay.py main_data.zip > replayed.txt
diff -u results.txt replayed.txt
```
