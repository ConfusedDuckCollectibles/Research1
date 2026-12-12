# Peak warming alone cannot classify the two Antarctic cavity tipping experiments

In [Naughten et al., Nature Climate Change (2026)](https://www.nature.com/articles/s41558-026-02809-4), some simulated Antarctic ice-shelf cavities changed to a warmer state while others did not. We extracted the individual markers in [Figure 5](https://www.nature.com/articles/s41558-026-02809-4/figures/5) to distinguish a **bracket for the simulations** from a single temperature that predicts their outcomes.

## Where the classification breaks

| Cavity | Lowest peak warming among plotted tipping runs | Highest peak warming among plotted untipped runs | Overlap |
|---|---:|---:|---:|
| Ross | 3.813 °C | 3.943 °C | 0.130 °C |
| Filchner–Ronne | 5.385 °C | 5.911 °C | 0.526 °C |

These are effective global temperatures above the preindustrial baseline as defined by the paper. Even the best single cutoff misclassifies at least one visible Ross outcome and two visible Filchner–Ronne outcomes. This is a statement about the plotted trajectories, not independent error rates or real-world probabilities. Some of the warmest tipping peaks are outside the axes; adding cases cannot reduce the minimum number of errors on the visible cases. The authors already describe trajectory-dependent tipping; the reconstruction puts a size on that overlap.

The recovery markers reveal a second distinction. **Every plotted Filchner–Ronne recovery is at least 0.499 °C colder than every plotted Filchner–Ronne onset.** The Ross sets are not separated: the warmest plotted recovery is 0.391 °C above the coolest plotted onset. These are comparisons across the displayed ensembles, not paired differences for particular trajectories; they do not show that any one Ross trajectory recovered above its own onset temperature.

## The absolute temperature scale is a separate assumption

The [released analysis](https://zenodo.org/records/23236816) applies a common +1.545 °C adjustment for a salinity bias. Any uniform alternative leaves the overlaps and cross-sample recovery separations unchanged. It moves the absolute temperature labels. For illustration only, the paper reports a smaller 0.048 salinity bias in its historical simulations that include other forcings. Keeping the paper’s freshening slope fixed at 0.098 salinity units per °C and substituting that smaller bias would give a +0.490 °C adjustment, shifting both brackets down by 1.055 °C. The resulting illustrative brackets would be 2.75–3.52 °C for Ross and 4.10–4.90 °C for Filchner–Ronne. The experiments are not interchangeable: **these shifted numbers are not alternative forecasts or a recommended correction.** They show what the threshold labels depend on.

## Reproduce

With Python and PyMuPDF installed, run `python3 replay.py`, or pass a local copy of the article PDF. The script reads the color-marker centers from the vector figure and verifies the visible counts and ordering. An independently rasterized copy was checked for the extremal peak markers. We did not rerun the coupled climate model, estimate likelihood of tipping in the real ocean, or infer the distribution of future sea-level rise. No third-party figure is redistributed. Not externally peer reviewed.
