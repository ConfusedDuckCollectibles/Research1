# The quoted uncertainty in an Antarctic ice-loss calibration is a two-sigma interval

The observational input in Lin et al.’s Antarctic sea-level projection is written as **158 ± 14 gigatonnes per year**, or **0.44 ± 0.04 mm/year** in sea-level equivalent. In the cited source, the matching value is **158.2 ± 13.6 Gt/year at two standard deviations**, not one. Lin et al.’s written Gaussian likelihood uses the quoted observational uncertainty as the standard deviation. Taken literally, this makes the likelihood about **twice as wide** as the cited uncertainty would imply.

There is a separate ambiguity about the trend being compared. The cited source reports several versions of the satellite-derived trend, and the number quoted by Lin et al. matches the version **without** climate-index covariates. Lin et al. describe the input as having decadal variability removed. A documented regression that removes fluctuations around **detrended** climate indices happens to retain the same central estimate, but it has a different uncertainty. Removing the full, trending index contributions is a different choice and also changes the central estimate.

| King et al. observational fit | Loss (Gt/year) | Reported two-sigma half-width (Gt/year) | Converted one-sigma width (mm/year) |
|---|---:|---:|---:|
| Without climate indices, Tables 1–3 | 158.2 | 13.6 | 0.01873 |
| Detrended indices, Table 3 | 158.2 | 6.7 | 0.00923 |
| Full station-based SAM and Niño3.4 indices, Table 1 | 90.3 | 32.3 | 0.04449 |
| Alternative full climate indices, Table 2 | 60.9 | 33.5 | 0.04614 |

The conversion uses 363 Gt per millimetre of global mean sea level. Using 360 instead changes the converted widths by less than 1%.

## Why it matters

In the stated likelihood, an ice-sheet simulation whose recent trend misses the observational target by **0.08 mm/year** gets **13.5%** of the relative weight of a perfect match with a standard deviation of 0.04 mm/year. With the cited no-index result converted to one sigma, it gets **0.011%**, about 1,235 times less relative weight. This calculation compares each likelihood to its own maximum. It is not a recalibration of the ice-sheet ensemble.

The two studies fit different time windows: King et al.'s satellite trend spans 2002–2021, while Lin et al. compare it with an emulator trend over 2015–2021. Using a wider likelihood to allow for that mismatch or for model error can be reasonable, but that is an additional assumption, distinct from using the cited observation’s one-sigma error. A rerun should state which regression supplied the central value, how the width was chosen, and whether any extra model error was included.

**Scope:** This checks the input and likelihood **as written**. It does not establish what width the published notebook actually used, how the 2100 probabilities would change under a rerun, or that the direction of Antarctic ice loss changes. The emulator archive did not download successfully during this check. No raw observations, source PDFs, or third-party code are redistributed here.

## Readback and sources

- [Lin et al., Nature Geoscience (2026)](https://doi.org/10.1038/s41561-026-02102-1), Methods, “Bayesian calibration and high-end SLR schemes,” Eq. 11.
- [King et al., Nature Geoscience (2023), official Supplementary Information](https://static-content.springer.com/esm/art%3A10.1038%2Fs41561-023-01317-w/MediaObjects/41561_2023_1317_MOESM1_ESM.pdf), Supplementary Tables 1–3 and the complete Antarctic Ice Sheet (“AIS”) row. [Original article](https://doi.org/10.1038/s41561-023-01317-w).
- [Conversion convention](https://doi.org/10.1029/2019RG000663), Table 1 note.

Download the official King supplement as `king-sup.pdf` and run `python replay.py` with PyMuPDF and Poppler `pdftotext` installed. Two PDF readers independently recover all four numbers from each row. [Recorded readback](replay.txt). The source PDF's SHA-256 is `dc5b0a4b2bd37f008b9f78441e9acfb117492f305b6ef5380667970f44be4e57`. AI-assisted analysis; not externally peer reviewed.
