# How surprising is the LZ recoil in a fixed high-energy bin model?

LUX-ZEPLIN recorded one unusually energetic recoil in its xenon detector. A [December interpretation preprint](https://arxiv.org/html/2612.13677v1) quotes a local score near 3.6σ for models that put all their detectable signal in the highest energy slice. In that limit its binned likelihood simplifies enough to calculate the background probability directly, without interpreting the square root of a likelihood ratio as a Gaussian sigma.

**Result:** The vector curves in [LZ Figure 5](https://arxiv.org/html/2609.02823v1) reproduce a square-root likelihood-ratio score of **3.619** for the fixed high-slice signal shape. That number would give a one-sided Gaussian probability of **0.000148**. Direct enumeration of the same binned Poisson model gives approximately **0.000248**, or **3.48σ** when converted back to the one-sided Gaussian scale. Scaling the digitized background to the caption’s nominal total gives **0.000268 (3.46σ)**. This is a local, projected calculation, not an update to the collaboration’s **2.6σ global** result from its different, unbinned model.

## Why the probability changes

We read the horizontal plateaus of the total background and reference nuclear-recoil signal in the upper-energy panel of Figure 5. With the signal confined to this slice, let `P[j]` be the normalized template probability in bin `j`, `b[j]` the expected background count, and `s` a nonnegative signal normalization. The log likelihood ratio is `sum(n[j] * log(1+s*P[j]/b[j])) - s`. For one event, the fit is ordered by `P[j]/b[j]`; several bins would look at least as signal-like as the observed one. Their background probabilities have to be counted too.

The digitized panel gives approximately **0.00981** expected background events in the 32 displayed bins; the caption reports **0.0106 ± 0.0008** for the panel. We give both results rather than assume why they differ. The binned fit conditions on the plotted shapes and treats bins with no trace as zero, not as a measured absence of background. It has no detector nuisance fit, event-position information within a bin, or scan over models. With the adopted fixed background, summing zero through three counts leaves at most **3.9 × 10⁻¹⁰** uncounted probability in the unscaled case. That truncation bound does not include uncertainty in the digitized template. A separate Poppler SVG extraction and an analytic probability bracket (count the six bins with equal-or-larger ratios, then bound multiple counts) corroborate the difference from the Gaussian tail.

The result checks the meaning of the projected likelihood score. It neither identifies dark matter nor shows which particle model, if any, caused the recoil. LZ itself handles detector effects and the look-elsewhere correction with a separate analysis.

## Reproduce

Download [the LZ v1 PDF](https://arxiv.org/pdf/2609.02823v1) as `lz.pdf`. Run `python3 audit.py lz.pdf` and `python3 audit.py lz.pdf 0.0106` (PyMuPDF and SciPy). For the independent path, run `pdftocairo -f 7 -l 7 -svg lz.pdf panel.svg` and then `python3 svgcheck.py`. No figure or proprietary event model is redistributed. AI-assisted independent audit; not peer reviewed.
