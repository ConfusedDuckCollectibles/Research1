# HD 181327: how much did the telescope roll, and what could Webb see?

**A reproducibility note, not a planet detection.** Courtoux et al. favor an instrumental explanation for their residual S1 and report no planet detection. We checked the observation geometry and recovered the published sensitivity curves directly from the paper's vector figure.

| Check | Result |
|---|---|
| Observation date | Both FITS headers say **September 4, 2023**. The paper's narrative agrees; Table 1 prints `04/09/2023` under a month/day/year label. |
| Roll leverage at S1 | The target headers differ by **7.000°** in `ROLL_REF` (7.008° in `PA_V3`). An on-sky source at S1's 0.506″ separation shifts only **0.0618″**, about **0.56 pixels** or **0.17 nominal FWHM**, for rotation about the same center. |
| Sensitivity near the inferred exterior planet orbit | At 62.5 au projected on the sky, Figure 4 gives approximately **11 μJy** in the favorable mask direction and **39 μJy** in the unfavorable one. |
| A 2-Jupiter-mass model | The paper's model spans **16–41 μJy**, with a central value of **26 μJy**. The central model clears the favorable threshold but not the unfavorable one. The central model is not excluded at every angle. |

### What this does and doesn't tell us

- The roll comparison has limited geometric leverage on a detector-fixed residual. It does **not** by itself confirm or refute S1. The authors already documented the poorer first roll and used the second for the final analysis. A later epoch could test a *fixed background source* against the star's motion (about 0.257″ in three years before parallax); that does not by itself distinguish a companion from an artifact that follows the star.
- A 61–64 au circular orbit coplanar with the paper's fixed 30° tilt model projects to separations of 1.106–1.340″. Across those radii, the favorable Figure 4 thresholds span 10.8–11.5 μJy and the unfavorable thresholds span 38.6–41.5 μJy. This comparison brackets radial thresholds, **not** completeness as a function of orbital position. The paper's 5-Jupiter-mass model (69–142 μJy) is brighter than both nominal curves in this radial span, conditional on the stated spectrum and sensitivity model.
- The 97±13 μJy reported for S1 is a fit to an already selected residual. Showing that the fit is brighter than the plotted curves at its radius would not establish independent significance or rule out the instrumental explanation.
- Figure 4's plotted horizontal levels are approximately 19, 27, 96, and 220 μJy; Table 5 gives 19, 26, 94, and 220 μJy. This small difference does not change the comparison. Section 4.5 also describes multiplying by transmission; if transmission means the fraction of intrinsic flux observed, converting an observed flux threshold to intrinsic flux requires dividing by that fraction. The wording alone does not establish what correction the authors implemented. We did not reprocess the telescope images or perform injection/recovery.

### Reproduce

Run `python3 audit.py` and compare with [results.txt](results.txt). It uses the extracted [figure vectors](figure4.json), [FITS header values](rolls.json), [MAST association](mast_record.json) and [Gaia DR3 query result](gaia_dr3.csv). The roll shift is the chord of a circle with radius equal to the candidate separation, and vector intensities are interpolated on the plot's log axis.

- [Courtoux et al., arXiv v1](https://arxiv.org/html/2612.07962v1), §2/Table 1, §3.1, §4.3, §4.5/Figure 4/Table 5. [Download the v1 source](https://arxiv.org/src/2612.07962v1); run `python3 extract.py images_v0/HD181327_obs007_stddev_wm2_2rolls.pdf` with PyMuPDF on the unpacked figure. The input PDF SHA-256 is `4567cfe73f280004c612065d354a1b58ee5cb62fee22372bf787180fe23d0151`.
- MAST [visit 006 FITS](https://mast.stsci.edu/api/v0.1/Download/file?uri=mast%3AJWST%2Fproduct%2Fjw03662006001_04101_00001_mirimage_rate.fits) and [visit 007 FITS](https://mast.stsci.edu/api/v0.1/Download/file?uri=mast%3AJWST%2Fproduct%2Fjw03662007001_04101_00001_mirimage_rate.fits): pass those two files in order to `python3 readheaders.py`. The public association is `jw03662-c1009_t005_miri_f1140c-mask1140` (MAST observation identifier 173798354).
- [Gaia archive](https://gea.esac.esa.int/archive/): `SELECT source_id,parallax,pmra,pmdec FROM gaiadr3.gaia_source WHERE source_id=6643589352010758400` (the saved row also includes sky coordinates and measurement errors). Distance is a simple inverse parallax, not a fitted distance posterior.
- STScI [MIRI observing modes](https://jwst-docs.stsci.edu/jwst-mid-infrared-instrument/miri-observing-modes) and [filter characteristics](https://jwst-docs.stsci.edu/jwst-mid-infrared-instrument/miri-instrumentation/miri-filters-and-dispersers): nominal 0.11″ pixel scale and 0.36″ F1140C FWHM for geometric comparison, not an empirical estimate of the attenuated off-axis image.
