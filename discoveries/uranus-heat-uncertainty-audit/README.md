# Checking the uncertainty on Uranus’s internal heat

**Reporting audit · December 1, 2026 · Not peer reviewed**

Uranus emits more energy than it absorbs from sunlight in the published analysis. A percentage in the paper, however, makes that excess look about ten times more precisely known than the paper's own annual energy budget indicates.

## What the paper reports

In [section 3 of Wang et al. (2025)](https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2025GL115660), the orbit-mean outgoing thermal flux is **0.692 ± 0.014 W/m²**; absorbed sunlight is **0.614 ± 0.012 W/m²**. Their difference is **0.078 ± 0.018 W/m²**. The same paragraph gives an outgoing-to-absorbed ratio of **1.13 ± 0.03**, but gives the excess as **12.52% ± 0.31%** of absorbed sunlight and **11.13% ± 0.27%** of emitted energy. The published February 2026 erratum corrects axis labels on two figures, not these percentage uncertainties. The numbers also appear in the [NASA-hosted article PDF](https://ntrs.nasa.gov/api/citations/20250009573/downloads/NixonInternalSTI.pdf?attachment=true#page=6).

## Two checks

1. **Use the reported energy ratio directly.** If the excess and the ratio are both defined from the orbit-mean fluxes, the excess as a share of absorbed sunlight is exactly the ratio minus one. Subtracting one leaves the uncertainty unchanged: **1.13 ± 0.03** becomes **13% ± 3 percentage points**, not ±0.31 percentage points. For the emitted-energy denominator, the corresponding function is one minus the reciprocal. Its approximate propagated uncertainty is **2.35 percentage points**.
2. **Use the reported flux uncertainties.** Treating the printed uncertainties as standard deviations for the same quantities, the difference uncertainty implies a covariance between emitted and absorbed flux. Propagating that reported uncertainty gives about **3.09** and **2.44 percentage points** for the absorbed and emitted references, respectively. Even allowing any covariance between the numerator and denominator of either normalized ratio, the first-order uncertainties cannot be as small as the printed percentage values. The code verifies this bound even with independent rounding allowances for every printed flux and uncertainty.

We did not recover the authors’ exact averaging or uncertainty pipeline. These checks concern the stated normalization of the orbit-mean heat budget; they do not determine the source of the reporting discrepancy. They do not challenge the absolute flux estimate or the conclusion of positive internal heat. [Irwin et al.](https://doi.org/10.1093/mnras/staf800) found a broadly consistent ratio using different absorbed-light modeling and a shared Voyager-era thermal anchor, so it is not an independent measurement of the outgoing budget. Better measurements across seasons would test the assumption that the Voyager thermal measurement represents the full orbit.

Run `node replay.cjs` with Node.js. The replay propagates uncertainties via two equivalent coordinate systems and prints the comparison in [expected.json](expected.json). Only published numerical summaries were used. Prepared with AI assistance for Research1.
