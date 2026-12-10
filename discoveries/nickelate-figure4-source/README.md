# The nickelate Figure 4 workbook contains the wrong transition-temperature series

In Lee et al., [*High-temperature superconductivity in Nd₀.₈₅Sr₀.₁₅NiO₂ membranes under pressure*](https://doi.org/10.1038/s41586-026-11385-8), the source workbook attached to Figure 4 does not reproduce its headline pressure–temperature plot. **All 49 membrane rows in the workbook match the 90% resistance criterion instead of the 99.5% onset criterion used in the plot.** The onset data are available in the same paper, in **Extended Data Figure 8a**. Using those values reproduces the printed slope. This is a source-file mismatch, not a challenge to the observed rise in transition temperature.

| Numerical input | Pooled straight-line slope | Sample 2 at 91.5 GPa |
| --- | ---: | ---: |
| Figure 4 workbook (matches Extended Data Fig. 8b, 90%) | 0.594733 K/GPa | 67.16 K |
| Extended Data Fig. 8a workbook (99.5% onset) | 0.657370 K/GPa | 74.20 K |

The paper's Figure 4 labels the slope **0.66 ± 0.04 K/GPa**. An unweighted fit to the nominal pressures in its linked workbook instead yields about **0.595 K/GPa**, 9.5% below the fit to the onset table. These are separate resistance thresholds on the same broad transitions, not temperatures from different samples. The largest row-wise temperature difference is **9.00 K**, for sample 3 at 65.5 GPa.

## Checks

- An exact numeric comparison, keyed by specimen and pressure, matches every pressure, pressure uncertainty, and temperature in the Figure 4 membrane table to panel 8b. Panel 8a uses all the same pressures and uncertainties, but all 49 onset temperatures are higher. Comparison materials in Figure 4 are not part of this check.
- In the authors' [published peer-review file](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-026-11385-8/MediaObjects/41586_2026_11385_MOESM1_ESM.pdf), their final response to referee 1, point 1.1, identifies 99.5% as the Figure 4 criterion. The publisher's image independently agrees: the two rightmost blue membrane markers are approximately 74.20 and 68.71 K, close to panel 8a's 74.20 and 68.78 K, not panel 8b's 67.16 and 62.05 K.
- The regression uses the nominal measurements, without propagating pressure errors; it recovers the curve's reported point slope, not its uncertainty. This audit does not re-evaluate the superconductivity assignment, predict behavior above the measured pressure range, or claim zero resistance at 74 K. It has not been externally peer reviewed.

## Replay

Download [Figure 4 Source Data](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-026-11385-8/MediaObjects/41586_2026_11385_MOESM5_ESM.xlsx) as `inputs/fig4.xlsx` and [Extended Data Figure 8 Source Data](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-026-11385-8/MediaObjects/41586_2026_11385_MOESM14_ESM.xlsx) as `inputs/ed8.xlsx`. Run `python audit.py inputs` using the standard library. For the independent marker check, install Pillow and add `--image fig4.png` after downloading [the 1055×769 publisher figure](https://media.springernature.com/lw1200/springer-static/image/art%3A10.1038%2Fs41586-026-11385-8/MediaObjects/41586_2026_11385_Fig4_HTML.png). See [expected output](results.txt).

| File | SHA-256 |
| --- | --- |
| Figure 4 workbook | `c7ce78accc055b3d14e865e267d7f4d4bef9e5a9ab4ef1235bfc6a52d36abc41` |
| Extended Data Figure 8 workbook | `48e60bff073c7fd1539d81a1a1d680ad5ac36b72c970e690f185240924dcf2c7` |
| Figure 4 publisher image | `fb9bc3e7297c00d64c36a1edb68278ffeb27a8c50e9452d096ae7137106be28c` |

The source data and image are not redistributed.
