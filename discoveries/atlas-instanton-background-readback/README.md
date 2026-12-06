# An ATLAS instanton-search cross-check: the background totals differ across public plots

**The published figures do not show a common background total for the signal region.** Summing the vector plots gives about 29,329 background events in the classifier plot and 27,478–27,689 in the sphericity and thrust plots. The paper reports about 28,800. The observed-data and stacked-signal totals are much more consistent across these displays. This is a reproducibility finding about plotted central values, **not** a new significance estimate, a finding of a fit error, or an explanation of the excess.

## What was checked

ATLAS reports a 3.5σ excess over its minimum-bias background model in a first search for low-mass QCD instantons. [The paper and appendix](https://arxiv.org/html/2611.22092v2) report 32,789 observations in the signal region, 28,786.90 fitted background events, and 3,941.95 fitted signal events. [The public ATLAS figure release](https://atlas.web.cern.ch/Atlas/GROUPS/PHYSICS/PAPERS/STDM-2021-01/) describes the event-shape plots as signal-region projections, using simulated correlations for the background. It also explains that data and signal yields in these displays carry non-closure weights used in the background-estimation method. The release does not provide the underlying projection arrays, weights, or likelihood workspace on that page.

Approximate weighted yields read from the vector figures:

| Display | Data | Background | Stacked signal |
|---|---:|---:|---:|
| Figure 4, six signal-region classifier bins | 32,786 | 29,329 | 3,916 |
| Figure 2, sphericity-D | 32,775 | 27,689 | 3,915 |
| Auxiliary Figures 6a–6f, six event-shape views of the same region | 32,779–32,789 | 27,478–27,581 | 3,914–3,917 |

These are readbacks, so the last digits are not official counts. The plots' background sums differ by up to about 1,850 between displays, or 6.4% of the paper's fitted background. Compared with the reported background, the largest event-shape shortfall is about 1,309, one-third of the reported signal yield. That scale comparison is **not** a subtraction from the signal estimate.

We recovered the histogram steps and data markers from the upper PDF panels, recovered the background a second way from the printed data/background ratios, and independently extracted the stacked polygons with Poppler instead of MuPDF. For Figure 4, Figure 2 and two auxiliary plots, the second vector implementation agrees on the background sum within two weighted events. Any near-zero clipped bins were treated as zero in the plotted sum; omitted contributions at the drawn lower axis boundary are much too small to account for the difference.

## What survives a normalization check

The sphericity-D plot is not just a normalization effect. After scaling data and background separately to unit area, about 15.2% of the data lie above D=0.5, versus 13.8% of the projected background and 26.0% of the fitted signal template. For D≥0.7, the corresponding fractions are 4.61%, 3.92%, and 9.34%. These are descriptive comparisons on the same selected events, not independent tests of the instanton hypothesis.

Different weighting conventions or projection steps could account for the background discrepancy. We cannot infer its cause, recover the systematic covariance, or refit the main result from the plots. The useful next disclosure would be the weighted per-bin background used in the fit, the normalization after projection, and the weights linking them. Reusing the displayed event-shape background as if it summed to the likelihood background can overstate the visual excess.

## Replay

With Python, NumPy, PyMuPDF, curl, and Poppler's pdftocairo installed, run `bash replay.sh`. This downloads the ATLAS PDFs from the public figure page, checks hashes, and reproduces the readbacks and independent vector check. PDFs are not redistributed here. Analysis and code were produced with AI assistance; this is not externally peer reviewed.
