# A Hubble smoothing check for NGC 1052–DF2

**The luminosity curve shown in Figure 3 of Shen et al. (2021) is too sharply peaked to have been smoothed with the stated 0.4-magnitude Gaussian.** On the published curve, three neighboring points imply a width no larger than about 0.19 magnitude. Allowing for generous image-readout shifts moves that bound only to 0.22. An independent reconstruction using the authors’ public star measurements matches the plotted counts far better at 0.028 magnitudes than at 0.4.

This is a reproducibility finding about one Hubble plot, **not** a new distance measurement, a rejection of the paper’s separate stellar-population fit, or a conclusion about dark matter. It has not been independently peer reviewed.

### What we checked

[The published Hubble paper](https://doi.org/10.3847/2041-8213/ac0335), §4.2, gives a Gaussian standard deviation of 0.4 mag. Figure 3’s caption identifies its middle panel as the binned and smoothed luminosity function. We tested the published-panel image, not a redrawn illustration. At magnitudes 27.823, 27.902 and 27.973, the counts read approximately 271.3, 283.1 and 252.9.

For any distribution of nonnegative counts smoothed by a Gaussian of standard deviation σ, `log f(m) + m²/(2σ²)` is convex. This follows by completing the square: after multiplication by `exp(m²/(2σ²))`, the curve is a positive sum of exponentials linear in magnitude. Between two measured magnitudes, therefore, the observed middle log-count can exceed the chord by at most `(m−m_left)(m_right−m)/(2σ²)`. The observed excess is 0.0794; a 0.4-magnitude Gaussian permits only 0.0176. Even allowing ±2 pixels vertically, ±3 horizontally and axis calibration changes in the normalized figure, the inferred upper bound is 0.2213 mag.

We also applied the paper’s stated color cut to the public Hubble photometry (5,375 of 10,438 detections). Scanning nearby bin widths and phases, and allowing both model curves a free scale and offset, the central plotted segment matches a 0.028-mag kernel to about 1.64 counts RMS versus 17.44 counts at 0.4 mag. A width of 0.4 **bins** at ~0.07 mag/bin would have the right scale, but we did not access the authors’ plotting code and cannot determine what setting was used. Neither test establishes the precise width used in the edge detector or changes the separate forward-model likelihood.

### Why this matters

The [later Webb measurement](https://doi.org/10.3847/2041-8213/ae77ef) places DF2 at 17.6 ± 0.6 Mpc, versus the earlier Hubble estimate above 21 Mpc. Under the 2021 paper’s optical calibration, Webb’s central estimate corresponds to an Hubble tip near 27.17 mag. The earlier forward fit searched tip values only between 27.5 and 27.8 mag, so its reported statistical error does not measure how well the same fit would compare with the later Webb distance. Its full stellar-population and artificial-star model is needed for that comparison. The new distance ordering also matters to how the nearby galaxies’ past trajectories are interpreted; this audit does not establish which trajectory is correct.

### Reproduce

Download either the publisher PDF or the identical version hosted by [NASA/STScI](https://assets.science.nasa.gov/content/dam/science/missions/hubble/releases/2021/06/STScI-01F7VA5YVCYBS4DFYTA8TR2JJW.pdf) (six pages), and the [authors’ photometry catalog at its pinned revision](https://github.com/zilishen/NGC1052-DF2-public/blob/2e4d09057d3bfac1798a37618fe98fe8071c4f6e/Phot_1to4_Reff.dat). The input files remain with their publishers. Run:

```sh
python -m pip install numpy scipy pillow pymupdf
python replay.py path/to/article.pdf path/to/Phot_1to4_Reff.dat
```

[Verified output](replay.txt). The code and calculations are this repository’s work; no third-party images or catalogs are republished.
