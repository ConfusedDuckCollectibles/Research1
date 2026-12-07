# How much does the South Pacific carbonate contrast depend on timing?

An independent check of the four South Pacific sediment cores in [Iwasaki et al. (2026)](https://doi.org/10.1038/s41467-026-79497-3). This is separate from the [North Atlantic volume audit](../). It tests the depth contrast directly in carbonate units, not the estimated atmospheric carbon budget.

## Main results

| Transition | Common stage windows, no age shift | Independent core shifts up to ±5 ka | Also perturb each stage boundary by up to 0.5 ka on a three-point grid |
|---|---:|---:|---:|
| MIS 5e → 5d–5b | +8.02 | +0.63 to +11.22 | −0.45 to +11.22 |
| MIS 5a → 4 | +30.50 | +5.63 to +32.33 | −0.33 to +32.69 |
| MIS 3 → 2 | −1.41 | −8.75 to +2.33 | −10.05 to +2.41 |

Values are micromoles per kilogram. The contrast is the average change at the two deeper sites minus the average change at the two shallower ones. A positive value indicates that the deeper cores shifted toward higher carbonate relative to the shallower cores, compared with the preceding stage. This is a four-site change contrast, not the absolute vertical gradient or carbon inventory.

**The strongest signal remains MIS 4.** With fixed stage boundaries, even allowing all four cores to move independently by up to 5,000 years leaves a positive contrast. At that limit, however, either U1544 (shallower) or U1539 (deeper) can change its own sign. When we also perturb the common stage boundaries in half-kiloyear steps, the smallest MIS 4 contrast falls just below zero. Thus the site-level sign agreement is weaker than the no-shift comparison, and the most conservative joint timing stress does not uniquely identify the pooled sign. That joint extreme is not a probability or an inferred chronology.

**The public CSV does not fully reproduce the youngest plotted PC03 record.** The [2026 archive](https://doi.org/10.5281/zenodo.21904703) contains 20 PC03 age–carbonate pairs, starting at 24 ka. Vector extraction from Figure 2d recovers all 20 to within 0.25 ka and 0.5 micromoles per kilogram, but finds at least 20 additional plotted positions from about 11.84 to 26.94 ka (21 if two near-coincident paths are kept distinct). This count is unchanged under looser match windows of 0.5 ka/1.0 and 1 ka/1.5. The paper's Methods state that 40 PC03 samples were used; the published figure and archive cover different numbers of points. [An earlier study](https://doi.org/10.1038/s41467-022-33753-4) contains younger PC03 measurements, but we do not assume it is the exact input behind the 2026 figure. Adding the unmatched Figure 2d positions approximately, only as a graphical diagnostic, changes the unshifted MIS 3 → 2 contrast to −1.75 (−1.80 without merging) and the ±5 ka range to −9.95 to +2.10 (+2.06 without merging). The sign still depends on timing, so the archive discrepancy alone is not evidence that the paper's interpretation is wrong. It does not directly affect the older two windows assessed here.

## What this checks

We use equal-weight means of released numeric samples inside common half-open stage windows; the study instead chooses individual feature windows for some core/stage combinations. Our base cutoffs, rounded from the figure's stage shading to whole kiloyears, are 16, 37, 59, 73, 86, 115 and 132 ka. We retain the released carbonate values as numeric observations without extending the calibration above the proxy's responsive range, changing chemistry, or applying a new proxy fit.

For the age sensitivity each site's entire series is shifted by a constant. A stage mean changes only when a sample crosses a boundary, so the exact search visits each breakpoint and the interior of each interval, retaining shifts if both stage means are defined. The extrema of the pooled contrast are separable across the four independent shifts. A separate 5-year mesh reproduces the fixed-boundary extrema for this dataset (archive ages are recorded in 10-year increments). The boundary grid is an additional discrete stress test, not a confidence interval. The paper quantifies age uncertainty of about ±4–5 kyr for U1544; using the same shift range for the other sites is a sensitivity choice, not a claim about their age model uncertainties. Neither uncertainty in proxy calibration nor age-model covariances are propagated here.

## Replay

Python 3 standard library for the numerical audit; the optional figure check needs PyMuPDF. Run inside this folder:

```sh
mkdir -p inputs
python3 replay.py inputs --download
python3 independent.py inputs
curl -fLsS https://www.nature.com/articles/s41467-026-79497-3.pdf -o paper.pdf
python3 figure.py paper.pdf inputs
```

The input CSVs are checked against the Zenodo file hashes. The PDF used for vector extraction has SHA-256 `17484891547e6c3440e17b3bcd77b51f683097419cb1abb134ae42d94ccf1223`. No original figure, source data, or modified publisher image is redistributed. This audit has not been externally peer reviewed.
