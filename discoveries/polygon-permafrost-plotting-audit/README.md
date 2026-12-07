# A duplicated active-layer series in a permafrost projection archive

The [Painter–Gao–Abolt study](https://doi.org/10.1038/s41467-026-80197-1) models how thaw-driven uneven ground sinking can drain northern Alaska's ice-wedge polygon tundra. The [public plotting archive](https://doi.org/10.15485/3023308) contains a spreadsheet error in one active-layer-thickness series. The published figure does not repeat that error.

**Brooks Foothills and Prudhoe have identical values in all 90 rows of the medium-emissions (SSP2), with-precipitation-trend active-layer spreadsheet.** The curves plotted in Figure 6 tell a different story. Digitizing its vector paths, the Brooks Foothills active layer is about **1.585 m** thick in 2099, not the **1.482 m** reported in the workbook. Prudhoe is **1.482 m** in both. The biggest Brooks discrepancy is **0.321 m** in 2091, and 88 years differ by more than 1 mm. The disagreement could matter if someone trains or checks another model using the workbook instead of the figure.

This comparison subtracts the vector elevation of the top of permafrost from that of the ground at the same year. An affine vertical calibration using the archived ground curves matches them to within roughly 0.12 mm in the relevant panel. An independent calibration from the PDF's printed axis ticks recovers the same end-of-century thicknesses. All eight comparison curves from the SSP2 no-precipitation-trend and SSP5 with-precipitation-trend panels agree with their workbooks to within 0.8 mm. In the affected panel, the three other locations agree within 0.21 mm. This is an archive-to-figure replay, not a recovery of original ATS model output.

## Does this change the wetting/drying result?

The plotted depth and runoff workbooks available for Figures 3–4 have 30 numerical rows for each of the first two periods and 29 for the stated 30-year late period. Five of six also end with one or two rows near zero across every scenario. They carry no year field, and the late zeros could be real outputs, partial-year processing, or placeholders. We do not infer which year or years are absent or reassign those values.

We tested the sign of the late-minus-early median after allowing the missing late row to take **any** value. We also considered discarding the terminal near-zero rows and allowing each of those values to vary arbitrarily. No supplied scenario reverses sign:

- Ponded depth decreases in all nine supplied subsidence cases and rises in the three no-subsidence cases. For example, Brooks Foothills with uniform subsidence drops by 0.66–0.69 cm; with no subsidence it rises by 0.31–0.84 cm.
- Runoff median increases in all 12 supplied cases, with or without subsidence. The effect-size ranges are in [results.txt](results.txt).

The plotting ZIP does not supply the Utqiagvik depth book, the Brooks Foothills runoff book, or Figure 5 spatial data. These checks do not cover those inputs, validate the model against observations, or establish a methane trend. They indicate that the workbook issues found here do not reverse the wetting/drying direction in the scenarios we could check.

## Reproduce

In an empty working directory, download the [published PDF](https://www.nature.com/articles/s41467-026-80197-1.pdf) as `paper.pdf` and the [authors' small plotting ZIP](https://data.ess-dive.lbl.gov/catalog/d1/mn/v2/object/ess-dive-bafd539f2882c2c-20260921T215651864) as `plots.zip`. Extract the ZIP into `plots/`. Run `python3 replay.py` and `python3 independent.py` from that working directory with PyMuPDF, NumPy and openpyxl installed. The spreadsheet metadata declares a one-cell read range despite containing the complete saved cells, so the reader resets the declared dimensions.

Checked SHA-256 hashes: PDF `5c614618c302a4fe9692041f679b751a76c5e5f01d2dd364d5d83dadd7af9f0f`; ZIP `25698b3252fb81c153874b43d7eb3c801603c548cfc30923e4efbc29ec9e631a`. Inputs are not mirrored. Independent reproducibility check, not externally peer reviewed.
