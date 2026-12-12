# Two central North Pacific cores do not show the same glacial oxygen drop

Tetard et al. report evidence for a changing eastern North Pacific oxygen minimum zone. They describe a drop of about **0.50 to 0.10 mL/L** from the Last Glacial Maximum to the early Holocene at two central sites, MD02-2508 and MD02-2519 (paper text alongside Fig. 2). This check asks whether that magnitude represents both archived core series over fixed age windows. **It does not reproduce as a representative change in either core. One core shows a smaller decline; the other is close to flat, with a slightly higher early-Holocene mean at its archived ages.**

## What reproduces

I independently evaluated the archive's BFAex oxygen formula from its five organism-abundance columns and the remainder. It matches every cached oxygen value used from the two worksheets to within (10^{-11}) mL/L. The calculation below uses the authors' oxygen reconstructions, not a new calibration.

| Core (water depth) | Glacial mean, 19–23 ka | Broader glacial mean, 19–26.5 ka | Early-Holocene mean, 8.2–11.7 ka | Broader glacial minus early Holocene |
|---|---:|---:|---:|---:|
| MD02-2508 (606 m) | 0.165 | 0.252 | 0.068 | **+0.184** |
| MD02-2519 (955 m) | 0.120 | 0.129 | 0.142 | **−0.013** |

All values are mL/L; the age windows are in thousands of years before present. The means weight the linearly interpolated series by time, so dense sampling does not get extra weight. Ordinary means of the dated samples give the same directions in both windows. The unweighted average of the two broader glacial core means is **0.190 mL/L**, versus **0.105 mL/L** in the early Holocene. This two-core average is not a regional or depth-weighted average.

A value near **0.50** does appear: **0.490 mL/L at 23.057 ka** in MD02-2508, its maximum dated sample in the broader glacial window. The corresponding maximum for MD02-2519 is **0.306 mL/L**. This distinguishes an individual high value from a typical condition shared by the two sites. It does not show that Fig. 2 is drawn incorrectly or that the paper meant a formally windowed average.

## What age choices can change

Moving each entire window independently by any amount up to **1,000 years** in either direction gives the following ranges for the broader glacial-minus-early difference: **+0.141 to +0.187 mL/L** at MD02-2508 and **−0.074 to +0.022 mL/L** at MD02-2519. Using the narrower glacial window instead gives **+0.045 to +0.178** and **−0.075 to +0.006 mL/L**, respectively. In both windows the first core stays in the direction of declining oxygen, but the second can cross zero. The replay checks the interval boundaries and the roots of the piecewise-linear derivative, so these ranges are not an artifact of the shift-grid spacing.

This is a check of the reported **central proxy estimates** in two cores. The shift range is a sensitivity test, not an age-model confidence interval. It does not address the calibration uncertainty shown in the figure, the volume or footprint of the whole oxygen minimum zone, water at other depths, or the circulation mechanism inferred from the wider network and simulations. The key missing comparison is an explicit age window and aggregation rule for the two-core value in the paper's text. This note is not externally peer reviewed.

## Sources and replay

- [Tetard et al., Nature Geoscience (2026)](https://doi.org/10.1038/s41561-026-02122-x), text on PDF page 2 and Fig. 2 on page 3.
- [The authors' public data archive](https://doi.org/10.5281/zenodo.21784350). Download `Dissolved_O2_data_from_benthic_foraminifera.xlsx` from record 21784350. Its SHA-256 in this check was `e2f3481c2ad6c58156b55d9a387c1632cc124ec65125b41f7a1bb85244e241ca`. Source data are credited to Tetard et al.; no spreadsheet or figure is copied into this repository.
- The broader glacial window follows the approximate [global ice-sheet bracket of Clark et al.](https://doi.org/10.1126/science.1172873); the early-Holocene interval is a rounded bracket following [Walker et al.](https://doi.org/10.1002/jqs.3097). Neither is claimed to be the original calculation window.

Run `python replay.py /path/to/Dissolved_O2_data_from_benthic_foraminifera.xlsx`. The [expected output](expected.txt) uses Python's standard library only. A separate OpenPyXL/NumPy reading and integration agreed with the window results, and a dense shift grid independently checked the continuous shift extrema.
