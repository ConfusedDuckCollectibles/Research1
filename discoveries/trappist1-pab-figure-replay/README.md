# Two TRAPPIST-1 Paβ epochs do not replay from the displayed spectra

**Finding:** The December 2026 TRAPPIST-1 preprint compares the brightness of a narrow spectral region near hydrogen Paschen-beta (Paβ) with total near-infrared brightness. Replaying the published example’s window calculation on the spectra displayed in the source files gets within 90 parts per million of seven plotted ratios. The July 2018 and July 2020 ratios differ by about **1,471 and 1,864 ppm**, respectively. In July 2020 the plotted ratio is below the replay for every displayed individual spectrum. This identifies a reproducibility gap between the two displays, not an error in the Hubble data or evidence against stellar activity.

## What is compared

We used the vector copies of Figures 2, 7, and 8 in [Amaro et al., arXiv:2612.17311v1](https://arxiv.org/abs/2612.17311v1). Figure 2 shows spectra with a different vertical display offset for each visit; Figure 7 illustrates the May 2016 line and continuum measurements; Figure 8 displays the final ratios and broadband brightness for nine visits. The [MAST collection](https://doi.org/10.17909/7jz3-4s60) identifies the original Hubble observations. This audit uses the reduced spectra in the figure files, not a new reduction of the original observations.

1. **Verify the worked example.** The Figure 7 continuum markers give 8.96095 and 8.91023 in its plotted flux-density units. Both match the unweighted means of the sample centers inside the two continuum windows, to better than 0.00001 in those units. They do not match integrals of the piecewise-linear spectrum over the full stated windows (8.97985 and 8.89148). The line marker agrees closely with an integral across the line; either a trapezoid over in-window sample centers normalized by their span, or piecewise-linear interpolation to the exact wavelength edges, is close. This does not identify the original implementation, but it gives a concrete reconstruction to test against the other figures.
2. **Recover the nine sets of spectra.** The centers of the plotted vertical error bars give 458 spectra with 117 samples each, indexed in drawing order and grouped by color. After reversing the one-unit visit spacing and matching the common vertical zero point with the worked example’s mean spectrum, the first-visit spectrum agrees with Figure 7 across the illustrated band (residual standard deviation 0.00032 in plotted flux units). A separate Poppler-to-SVG pass recovers all 53,586 sample positions within 0.004 PDF points.
3. **Apply one rule to every visit.** Use the two continuum sample means and the trapezoidal line average over in-window centers, forming the same line-to-interpolated-continuum ratio as the paper. Figure 8 marker positions give the published comparison, independent of the reconstruction from Figure 2.

| Visit | Figure 8 ratio | Replay from Figure 2 | Replay minus display (ppm of unit ratio) |
|---|---:|---:|---:|
| 2016-05-04 | 1.013773 | 1.013770 | −3 |
| 2016-12-03 | 1.010853 | 1.010784 | −69 |
| 2016-12-29 | 1.010056 | 1.010048 | −8 |
| 2017-01-09 | 1.010049 | 1.010030 | −19 |
| 2017-01-10 | 1.010497 | 1.010480 | −18 |
| 2017-12-10 | 1.008569 | 1.008527 | −42 |
| 2018-07-19 | 1.011557 | 1.013027 | +1,471 |
| 2019-09-24 | 1.010717 | 1.010628 | −89 |
| 2020-07-20 | 1.012829 | 1.014693 | +1,864 |

For July 2020 the replay range across 38 displayed exposures is 1.013306–1.015808. For this fixed-window calculation a nonnegative wavelength-independent average of any subset of spectra also lies in that interval: the resulting ratio is an average of the exposure ratios weighted by their positive continuum values. Reassigning the vertical offsets visit by visit to force agreement with the plotted broadband brightness, in either of two overlapping bands, leaves the July 2020 discrepancy to the lowest exposure above 468 ppm.

The Pearson coefficient with plotted broadband brightness is **0.704 in Figure 8**, **0.513** with the Figure 7-matched replay, and **0.572** when all three windows use piecewise-linear full-band integrals as described above. These values illustrate sensitivity to the unreconciled spectra, not three independent estimates of the physical effect. Additional masks, a different wavelength grid, wavelength-dependent weighting, or an intermediate data product could explain the gap. The nine-visit comparison also cannot establish an activity cycle. No claim is made about the provenance of the two discrepancies beyond what is visible, and the original broadband variability result is not reassessed.

## Reproduce

Download the [v1 source archive](https://arxiv.org/src/2612.17311v1) using arXiv’s source download, and extract it locally as `arxiv-source/`. Run `python3 check.py arxiv-source` with NumPy 2 and PyMuPDF installed. Add `--poppler` to repeat the independent SVG path recovery with `pdftocairo`. The archive is not redistributed here. This is an AI-assisted, post-publication reproducibility check and has not been independently peer reviewed.
