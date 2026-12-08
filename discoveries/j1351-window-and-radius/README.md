# J1351+0039: velocity-window and gas-radius checks

The [FAST and VLA study](https://arxiv.org/html/2612.06403v1) independently detects an optically dark hydrogen cloud and finds its radial profile consistent with a starless dark-matter halo. We checked two narrower questions: how much the reported core-flux fraction depends on the velocity window, and whether the plotted radial summaries by themselves fix the gas radius.

## Same velocity window, different flux fraction

We extracted the channel steps from the vector PDF of Figure 4. The original velocity windows yield a VLA-mask-to-FAST flux ratio of about **22%**, reproducing the paper. Integrating *both* plotted spectra over the VLA window yields **29.5–30.0%**; using the FAST window for both yields **23.7–23.9%**. The small ranges denote two ways of handling edge channels, not measurement uncertainty. The VLA spatial mask is fixed as plotted; this is not a fresh datacube extraction or an intrinsic core-mass fraction. It shows that the unmatched-window fraction should not be read as a geometric partition of the cloud.

Changing windows also raises the observed FAST centroid by about 4.85–5.32 km/s. Integrating the paper's fitted single FAST Gaussian over the two continuous windows predicts a **5.42 km/s** increase (427.37→432.79), even without an extra spectral component. This does not dispute spatially extended blueshifted gas. It shows that this particular centroid shift is not evidence by itself for a separately identifiable spectral component. At a common window the two plotted spectra still have different centroids.

## The projected outer gas fraction depends on the profile family

We recovered all seven annular points and their marginal error bars from the vector plot of Figure 5b. Under the paper's circular-Gaussian beam approximation and 3.6 Mpc distance, two nonnegative, radially nonincreasing projected profiles reproduce each plotted annulus within its marginal bar, and match the VLA peak to the map's quoted rms. Both have the same H I mass, 505,000 solar masses, within the stated FAST uncertainty.

| Profile witness | Projected mass inside 0.5 kpc | Projected mass outside 2 kpc |
| --- | ---: | ---: |
| Compact | 24.5% | 0% |
| Extended | 40.6% | 33.3% |

Each profile is a positive sum of centered uniform disks of different radii; the component list and predicted bins are in the replay. This is a nonuniqueness demonstration using the **published summaries**, not a confidence interval or an alternative physical halo model. The paper's compact 2 kpc conclusion comes from a hydrostatic fit and its assumptions. The two witnesses are not asserted to fit the full beam-correlated likelihood or the original visibilities, nor do they test optical darkness, the true gas extent, or the halo interpretation. Like the plotted comparison, the witness check uses the published annuli in their native velocity windows without a correction for spatially varying spectral line shape. The outer FAST lower bar is clipped by the logarithmic plot and is nonbinding for the two witnesses.

For the annular kernel, choose a point uniformly in each disk (squared radius uniform), add the instrument's 2D Gaussian displacement and integrate the probability of landing within the annulus. The replay checks this using both a noncentral chi-square CDF and numerical integration of the radial Gaussian density. The VLA peak is checked separately.

## Reproduce

Run `python spectra.py` and `python radial.py` (NumPy/SciPy installation as needed). `channels.json` is the numeric Figure 4 trace; `vectors.py` regenerates it with PyMuPDF from [arXiv v1 PDF](https://arxiv.org/pdf/2612.06403v1) saved as `article.pdf`; see `source.sha256`. Figure 5b coordinates used for the radial bounds were extracted relative to its 10¹⁹ and 10¹⁸ cm⁻² gridlines on PDF page 8. See [window output](spectra.out) and [radial output](radial.out). The underlying public discovery report is [Xu et al.](https://doi.org/10.1051/0004-6361/202662889).
