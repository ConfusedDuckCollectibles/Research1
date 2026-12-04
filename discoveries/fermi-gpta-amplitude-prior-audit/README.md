# Are the two Fermi gravitational-wave limits directly comparable?

**Not as a measure of improvement.** The 2022 headline limit was calculated with a prior that is uniform in the strain amplitude. The November 2026 preprint uses a prior uniform in its logarithm. Holding the older analysis fixed and changing only this prior moves its 95% upper bound from about **10.5 to 3.15 × 10⁻¹⁵**. That shift is larger than the difference between the two published headline numbers.

| Analysis at the same reference frequency and fixed spectrum | Amplitude prior | 95% upper limit (×10⁻¹⁵) |
| --- | --- | ---: |
| 2022 Fermi, archived 35-pulsar photon likelihoods, spin noise marginalized | Uniform in amplitude | 10.46 |
| Same archived likelihoods and same amplitude range | Uniform in log₁₀ amplitude | 3.15 |
| 2026 Fermi preprint, 122-day arrival times, spatially correlated model | Uniform in log₁₀ amplitude | 3.72 |

The first row reproduces the 2022 photon result in Supplementary Table S5 (10.5 in these units). The 2022 abstract rounds its headline to 10. The second row is a reweighting of that same historical likelihood, not an estimate from the newer observations. In particular, the historical calculation combines separate pulsar likelihoods for a common amplitude; the new preprint fits spatial correlations jointly, uses different noise models, and analyzes a longer time span. **The lower reweighted old number does not mean the older experiment was more sensitive.** The published 2.7× ratio correctly divides the headline values, but the ratio alone cannot tell how much sensitivity improved or attribute that improvement to shorter sampling intervals.

## How the replay works

The 2022 Fermi team published per-pulsar likelihood grids in its [Zenodo release](https://doi.org/10.5281/zenodo.6374291). We sum the 35 spin-noise-marginalized log likelihoods using the published sample rules. Both integrations use the same amplitude support, 10⁻²⁰ to 10⁻¹⁰, and the standard binary spectral index of 13/3. In log-amplitude coordinates, the flat-amplitude prior multiplies the density by a factor proportional to amplitude; the log-uniform prior does not. Integrating on the published nodes yields 10.46 and 3.15. As a separate numerical check, integrating the exact exponential on each line segment of the interpolated log likelihood yields 10.34 and 3.14. The small grid-method difference does not affect the comparison.

Run `python3 replay.py` inside this folder, or give it the local path to the original `code.tar.gz`. It verifies the archive hash and reads the public data in memory. No source data are bundled here.

## What this says about the radio signal

A 95% upper bound is not on its own a test that two instruments disagree. MeerKAT’s more comparable published Bayesian result, restricted to a narrow window around the same spectral index, is 4.07 (68% interval approximately 3.16–5.25) in the table’s units. Its value of 4.8 is from a different estimator with noise parameters fixed. These differences matter when comparing a limit against a measurement. No conclusion follows here about whether the radio signal is real. A matched-prior sensitivity comparison would need the 2026 amplitude posterior or likelihood and preferably matched signal injections, with the cadence and pulsar sample held fixed in turn.

**Sources:** [Fermi-LAT Collaboration, Science 2022 and supplement](https://arxiv.org/html/2204.05226v1); [Xia et al., 2026 preprint v1, Tables 1 and S5](https://arxiv.org/html/2611.35404v1); [Miles et al., MeerKAT, §4.3](https://arxiv.org/html/2412.01153).

AI-assisted reproducibility audit for Research1. Independent numerical replays were performed; this audit has not been externally peer reviewed.
