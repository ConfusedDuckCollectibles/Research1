# The slower pattern on Ross 458c survives separate visit calibrations

**The 4.2–4.6 μm band still favors a roughly 12-hour pattern** after letting each Webb visit have its own baseline, slope, and short-period waveform. Across four extraction and time-cut choices, adding a long component reduced held-out squared prediction error by 36–88% in this band. The same strict comparison was not consistently favorable in the other bands.

[Manjavacas et al.](https://doi.org/10.3847/2041-8213/aeaae4) and [Bull et al.](https://arxiv.org/html/2612.12190v1) favor a rotation near 12 hours rather than 6. Their Webb analyses use the **same** observation sequence. The second visit put the object about 0.14 arcseconds off the original position, so different assumptions about the two visits could affect the slower signal.

## Independent check of the archived exposures

We returned to the six public [MAST GO 5226](https://doi.org/10.17909/8gec-1805) calibrated two-dimensional NIRSpec files. We recentered the extraction on the observed trace separately per visit, then repeated it with five- and seven-pixel apertures and with or without trimming roughly 17 minutes from both ends of each visit. We fit 10-minute median bins. In each of six validation rounds we held out a contiguous stretch from both visits and selected periods using only the remaining points.

In the 4.2–4.6 μm band, a full-period waveform plus its half-period harmonic beat a shorter waveform plus its own overtone by 80–95% across these four checks. That simpler comparison also favored the longer model in the white, J and H bands. But when the short component could change independently between visits and the periods were tuned on training blocks, **only 4.2–4.6 μm consistently favored the longer component among the bands with the longer waveform preferred over the short-with-overtone model**. In particular, 4.6–5.0 μm was sensitive to the edge trim in the flexible comparison. The 3.8–4.2 μm band generally favored the shorter waveform in the simpler comparisons.

We also injected a pure 5.785-hour sinusoid on the actual Webb timestamps. After separate visit-median normalization, a fit with one common baseline and slope could recover a false 11.57-hour amplitude as large as 28% of the injected amplitude. Letting each visit have its own baseline and slope reduced the largest false amplitude to below 0.6% in this simulation. That shows why the explicit visit terms matter; it does not reproduce the authors’ full systematics pipelines.

## Limits and replay

This is an independent extraction and model check of the same photons, not a new epoch. The prediction scores are not false-alarm probabilities. The extraction uses the public pipeline wavelength grids and fixed apertures centered separately per visit; it does not duplicate the papers’ custom wavelength recalibration or pointing regressors. Differences in valid channels can affect the band comparisons. The data do not establish a more precise spin period, attribute the variability to a particular molecule, or settle the atmospheric mechanism.

Requires Python with NumPy (2 or later), SciPy and Astropy, plus `curl` and `sha256sum`. From this directory, run:

```sh
bash fetch.sh
python extract_cal.py
python fit_visits_tuned.py
python visit_step.py
```

The fetch downloads about 190 MB and checks all six archived FITS objects against the pinned hashes. If MAST reprocesses and replaces those files, the check fails rather than silently changing the experiment. No FITS or author figures are copied here. Original Research1 analysis using AI assistance; not externally peer reviewed.
