# What changes when M87’s better-resolved 86 GHz epoch gets its own diameter?

[Lee et al.](https://arxiv.org/abs/2612.16513v1) found recurring non-Gaussian structure in five 86 GHz observations of M87 spanning 2014–2020. Fitting one thin-ring diameter gives a characteristic size near 71 microarcseconds. That is a conditional scale estimate, not by itself a test of whether the same diameter fits every epoch.

**In the released fit curves, the five real epochs pay a larger penalty for sharing one diameter than the authors' fixed-source mock does.** Allowing a separate diameter for April 2018, the one observation with substantially better north–south coverage, removes roughly 60% of the real penalty. The same split removes almost none of the mock penalty. This does not distinguish actual source changes from epoch-dependent modeling or calibration.

## Test on the released curves

The source archive includes the vector PDFs for Fig. 2 (data) and Fig. 10 (a fixed thick ring plus a jet passed through the individual array coverages and noise). Reconstruct the colored paths in those two PDFs. Within each radial model, compare the product of the epoch densities at the best common diameter with the product of their separate peak heights:

```text
D = −2 log [max_d product_i p_i(d) / product_i max_d p_i(d)]
```

The individual normalization constants cancel. The 50–140 microarcsecond display range contains the reported maxima, and the product recovers the black joint curve's peak. The statistic measures tension **in the published score**, not significance. Their §4.1 uses the sum of reduced amplitude and closure-phase chi-squares to build the densities. We do not assume this has a calibrated likelihood-ratio distribution; the one published mock is a comparison, not a null ensemble.

| Curves used | Thin ring: common-diameter penalty | Uniform disk: common-diameter penalty |
| --- | ---: | ---: |
| Real epochs, one common diameter | 11.59 | 9.99 |
| Real epochs, one for 2018 and one for the other four | 4.68 | 4.16 |
| Fixed-source mock, one common diameter | 0.72 | 0.67 |
| Fixed-source mock, one for 2018 and one for the other four | 0.56 | 0.67 |

For the real thin-ring curve, the coarser four-epoch fit peaks near 72.9 microarcseconds; the resolved epoch peaks near 68.1. The corresponding disk peaks are 116.1 and 106.6 microarcseconds. Ring and disk diameters are separate model scales, not interchangeable physical radii.

The paper treats 5 microarcseconds as a common modeling uncertainty. A common offset can shift the size but not reconcile a between-epoch difference. As a sensitivity check, we shifted each curve by its model-specific recovery offset from the corresponding fixed-source test in Tables 4 and 5. The common-size penalty drops to **5.11–7.99 for the ring** and **5.60–9.09 for the disk** across the three illustrative offset choices. Allowing an arbitrary separate shift of up to 5 microarcseconds per epoch reduces the penalty further to 1.58 and 2.77. That last scenario is a bound on a deliberately flexible fit, not a measured calibration uncertainty.

## What would settle it

Recurring compact structure and a larger characteristic scale at 86 GHz than the roughly 42-microarcsecond feature at 230 GHz are distinct from exact invariance. The data-side comparison finds tension with one common scale under the plotted models. Another observation with good north–south coverage, or actual visibility likelihoods and a calibrated ensemble of fixed and changing sources, would help decide whether the apparent shift is in M87 or in the measurement. The [2018 ring study](https://doi.org/10.1038/s41586-023-05843-w) reports that its calibrated VLBI data are available on request; this note does not claim a visibility refit.

## Replay

Download the [pinned arXiv source archive](https://arxiv.org/src/2612.16513v1) and extract `ring_disk_pdf.pdf` and `synth_ring_disk_pdf.pdf`. The figures are read from the source archive, not redistributed here. With Poppler, NumPy and SciPy installed, run:

```sh
python replay.py ring_disk_pdf.pdf synth_ring_disk_pdf.pdf
```

This reads native paths via Poppler and checks the piecewise-linear product maxima continuously between knots. An independent reader using PyMuPDF and a dense 0.01-microarcsecond grid can be run as `python grid_check.py ring_disk_pdf.pdf synth_ring_disk_pdf.pdf`. It reproduces each common-size penalty to about 0.01 and the split to similar precision. Small differences come from how the two PDF readers represent path vertices and from grid sampling. Only the peak-ratio comparisons are used as findings. AI-assisted research, not peer reviewed.
