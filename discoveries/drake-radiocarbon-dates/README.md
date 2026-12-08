# Recovering Drake Passage sample years in the global radiocarbon compilation

**Result.** The 2026 global ocean radiocarbon release has **175 Drake Passage bottles with no usable collection date**, even though each matches a date-bearing row in both of the source archive's public tables. We recover **147 concordant dates**, **21 additional collection years** where the exact date is disputed, and leave **7 rows unresolved** because the source year conflicts with the cruise label. This adds previously invisible coverage to the time plots without changing any radiocarbon measurement or quality flag.

## Trace to the source

In [Mamnun et al.'s ship DIC release v1.2026](https://doi.org/10.5281/zenodo.22100029), the 175 rows have YEAR, MONTH and DAY all equal to the missing sentinel −9999. All are attributed to Guilderson et al. (2012). In the [NOAA archive for that study](https://www.ncei.noaa.gov/data/oceans/ncei/ocads/data/0144979/), both the exchange CSV and the original analytical text file have dates. Match on normalized cruise name, exact latitude, longitude, sample depth and radiocarbon value; for the original file allow its reported split-sample average. No matching by dates, filenames, or guessed years is used. Both source tables give exactly one date candidate per released row.

The two files agree on all 175 years: 28 in 2006, 35 in 2008, 78 in 2009, and 34 in 2010. They disagree on the date within the year for 22 rows: 21 from LMG06-03 and one from LMG10-06. Seven records have a source year of 2006 but a cruise code beginning LMG10. Six of those agree on the exact date across the two NOAA tables, but agreement between two renderings of one deposit does not resolve a disagreement with the cruise identifier. We retain both dates for inspection and leave all patch date fields blank on those seven rows. For the remaining 21 day conflicts we use year only, not an invented month/day.

The join and aggregate counts were checked both with a DataFrame implementation and with the supplied standard-library/decimal script. Use of the original analytical table is a provenance cross-check, not an independent physical measurement.

## Why it matters for a replay

The [paper](https://doi.org/10.5194/essd-18-8949-2026)'s [final Figure 1 notebook](https://github.com/nmamnun/ocean-delta14c-dataset/blob/v1.0/Notebooks/essd_manuscript_figure_1.ipynb) forms decimal years and drops rows that do not have valid dates before plotting the surface time series. Its final combined panel uses 20 m, matching the paper's caption; the prose also describes a 50 m surface definition. A spatial registry can keep a measurement visible on a map even while a date-based script omits it.

In a simple Drake Passage comparison box (54–64° S, 60–68° W), using only synthesis-accepted rows (QC=2) and keeping the seven suspect rows unresolved:

| Maximum depth and decade | Previously dated count / mean Δ¹⁴C | After conservative year restoration |
|---|---:|---:|
| 20 m, 2000s | 17 / −68.57‰ | 69 / −48.46‰ |
| 20 m, 2010s | 0 / unavailable | 28 / −30.78‰ |
| 50 m, 2000s | 27 / −64.56‰ | 87 / −51.11‰ |
| 50 m, 2010s | 0 / unavailable | 28 / −30.78‰ |

These are unweighted sample averages for a stated rectangle, not area-weighted estimates or evidence of a physical trend. Time of year and station coverage differ. Year-only rows can be used in decade bins without assigning a fake decimal date; a script requiring day-level dates must treat those separately. Using all 175 source years despite the seven conflicts would give a 2000s QC=2 mean of −47.03‰ at 20 m and −49.81‰ at 50 m, so the basic coverage result does not depend on accepting those suspicious labels.

## Replay and patch

Run `python3 verify.py [data-directory]`. It retrieves the original three public inputs if absent, checks their SHA-256 values, recreates `date-patch.csv` in the selected data folder and prints `results.txt`'s summary. The patch uses the one-based *data-row* number (not including the CSV header) for the exact release hash in `inputs.sha256`. Blank recovered fields are intentional; do not overwrite existing values or mistake a candidate archive date for a resolved date. The patch is not an upstream edit.
