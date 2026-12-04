# Does the new Gaia black hole mass hold up in an independent fit?

**Yes, within the same point-lens model.** Re-fitting 95 brightness and 95 position measurements reconstructed from the public figure gives **5.41 times the Sun's mass**, close to the study's posterior median of **5.44**. Removing each of 41 observing windows in turn gives best-fit masses of **5.15 to 5.71** solar masses. These tests use the same Gaia observations, not a second telescope or a new discovery.

The event is **GaiaDR4-ULENS-0826**, whose proposed lens is named Izanamisia. As the unseen object passed in front of a star, its gravity brightened the star and shifted its apparent position. Fitting both changes together, including Earth's motion during the event, gives a mass estimate without directly seeing the lens.

**Figure audit:** The right-hand trajectory panels in Figures 2 and 5 show the along-scan position residuals with reversed signs for all 321 plotted markers. The replay above uses the left-hand measurements and is unaffected. [See the check and run it yourself](FIGURE-CHECK.md).

## What the checks add

| Check | Result |
| --- | ---: |
| Joint minimum of the specified unblended point-lens model | 5.411 solar masses; angular Einstein radius 4.781 mas |
| Fit fixed at 3 solar masses, re-optimizing remaining parameters and testing both trajectories | Weighted residual sum of squares rises by 22.36 |
| Best fit on the opposite side of the source, with the mass free | 2.398 solar masses, but the statistic rises by 97.45 |
| Lensing with no annual microlensing parallax, still fitting the source's ordinary parallax | Statistic rises by 61.91 |
| Delete each observing window, with windows separated by gaps longer than 10 days | 41 refits, 5.15–5.71 solar masses |
| Remove observations within 60 days either side of the fitted peak | Best fit 5.07 solar masses |

The astrometric residual statistic alone is 272.48 for a newly refitted five-parameter source trajectory without lensing, versus approximately 92.93 in the joint lensing fit. That comparison allows the background star's position, proper motion and annual parallax to vary in both fits. The brightness-only data do not provide the angular size of the lensing track.

These are comparisons under the displayed Gaussian measurement errors, not revised credible intervals or model probabilities. In particular, the lower-mass trajectory is a genuine poorer fit in this replay, not a different candidate. The deletion range is a sensitivity check, not a confidence interval. This does not test arbitrary blended or multiple lenses, Gaia calibration errors, or whether the lens emits light.

## How to reproduce it

1. Run `python audit.py` and `python crosscheck.py` in this directory with NumPy and SciPy. The first eliminates the linear nuisance parameters at each trial; the second independently fits all 12 parameters simultaneously. Both recover the same two solutions.
2. The tables record the selected data shown in Figure 2(a) of [Kaczmarek et al., *Microlensing black holes from Gaia Data Release 4*, arXiv:2612.06217v1](https://arxiv.org/html/2612.06217v1). Run `python digitize.py 2612.06217.pdf` with PyMuPDF and the pinned [arXiv v1 PDF](https://arxiv.org/pdf/2612.06217v1) to recreate them. The black uncertainty-bar midpoints independently match the plotted astrometry markers. The 2D panels supply **only the directions of the scan and a check of the error lengths**, not the model-filled across-scan position. A test against the published five-parameter overlay using the Gaia catalog row predicts the digitized overlay to within 0.001 mas.
3. `earth-parallax.csv` contains Earth-barycentric parallax factors, computed from [NASA/JPL Horizons](https://ssd.jpl.nasa.gov/horizons/) for the observed times and the Gaia source coordinates. See [sources and inputs](SOURCES.md) to regenerate them. Earth rather than a spacecraft orbit is an approximation here. Our match to the overlaid five-parameter solution is a check of signs and scaling, not a cross-calibration of Gaia's spacecraft ephemeris.
4. See [numerical outputs](results.json) for the mass profile and all omission tests. The public Gaia catalog supplies the source coordinates, proper motion and ordinary parallax used in the overlay control. This is a **figure-level replay** of already-selected transit-averaged data; it does not rerun the raw detector cleaning or use the paper's posterior samples.

The digitized tables adapt the preprint's Figure 2(a) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); their source and transformations are listed in [SOURCES.md](SOURCES.md). Original finding classification: **independent numerical reproduction and robustness audit**, not a new black-hole discovery or a breakthrough.
