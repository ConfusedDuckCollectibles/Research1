# The X17 mass plot uses a wider error bar than the paper describes

**Scope:** public-figure reproducibility audit, not a discovery or exclusion of a new particle. The existence of X17 remains open.

A combined analysis of four nuclear and particle experiments put the mass of the proposed X17 particle around **16.88 MeV**. We recovered the contribution of the PADME experiment from that analysis's own figure. Its effective one-standard-deviation input is **0.05935 MeV**, about **10% wider** than the **0.05385 MeV** obtained by combining the two uncertainties the text says it used. The original preprint’s figure does match the two stated terms; the wider curve appears in the revised preprint and journal version. The revised effective width agrees closely with adding the separate **0.025 MeV** statistical term mentioned in a footnote. That is an inference about what the figure represents, not access to the authors' original fit code or confirmation of their implementation.

## What the figure establishes

The blue curves show the fit without PADME. The green curves show the fit with PADME. In either comparison, subtracting blue from green cancels the common nuclear curve; separately zeroing the curves only changes an additive constant. We fit that difference to a quadratic in mass. For a Gaussian mass input, the coefficient of the squared term is the inverse of the variance.

| Extraction | Effective PADME standard deviation (MeV) |
| --- | ---: |
| First preprint vector path, correlated nuclear case | 0.053826 |
| Revised preprint vector path, correlated nuclear case | 0.059346 |
| Revised preprint vector path, uncorrelated nuclear case | 0.059350 |
| Journal PDF, vector stroke centers, correlated case | 0.059349 |
| Journal PDF, independent raster finite differences | 0.05935–0.05942 |
| Two terms stated in Section 2: 0.02 and 0.05 | 0.053852 |
| Those two terms and the footnote's 0.025 | 0.059372 |

The original and revised preprints have the same correlated nuclear-only curve at the sampled masses, so that curve does not explain the change. The revised vector subtraction places the center at 16.900 MeV and implies an additional term of about 0.02494 MeV in quadrature. The correlated combined curve in the journal PDF reaches its minimum near 16.878 MeV, with a plotted Δχ² ≤ 1 interval of 16.8225–16.9330 MeV on our grid. This does **not** invalidate the rounded 16.88 MeV center, or change the fact that the scan found only a modest excess. It does show why combining just the two stated numbers does not reproduce Figure 2.

## Separate check on what the PADME scan can support

We recovered all 42 response markers and their displayed errors from the PADME collaboration's Figure 24. In a limited fit to those inputs using a Voigt resonance template and independently fitted linear baselines, both scans favor positive amplitude at the selected 16.90 MeV, but neither reaches 2 standard deviations in the models tested. With a template treating the published 1.725 MeV width parameter as FWHM in beam energy, their fixed-position fitted amplitudes are +1.21 ± 0.83 and +1.52 ± 0.89 percentage points. Their best positions when searched separately are about 17.128 and 16.924 MeV. Fixing the position after seeing both scans is not independent confirmation; the scanwise best positions are not a statistically established discrepancy either.

A second sensitivity calculation replaces the Gaussian peak summary with the bounded, nonnegative-amplitude profile from this simple fit. Using the correlated nuclear curve and a common baseline, the two-term Gaussian summary gives a Δχ² ≤ 9 range of roughly 16.73–17.03 MeV. The replacement profile with a 0.05 MeV profiled absolute-calibration term gives roughly 16.49–17.08 MeV in the FWHM example. These are **objective-function contours in a simplified replay**, not revised confidence limits. The profile lacks the original event-level nuisance model, normalization priors, pseudo-experiments and trial corrections. Several versions and both width conventions are in the script. The original PADME global result, around 1.8σ, is unchanged by this check.

The later [FASER preprint](https://arxiv.org/abs/2611.03904) tests a particular long-lived vector model and excludes its low-coupling window. It does not depend on resolving this Figure 2 discrepancy, and this audit does not reinterpret FASER.

## Reproduce

From this directory, run `bash replay.sh` with Python, NumPy, SciPy, Pillow, PyMuPDF, Poppler's `pdftoppm`, curl, tar, and sha256sum. It downloads official sources into a temporary directory, tests source identities, extracts the figures using vector geometry and a separate raster method, and reruns the optional scan sensitivity. The original PDFs, data and figures are not redistributed here.

- [Arias-Aragón et al., journal article](https://doi.org/10.1140/epjc/s10052-026-15587-2), Table 1, Section 2, footnote 2, and Figure 2. Its [first preprint](https://arxiv.org/abs/2504.11439v1) and [revised preprint](https://arxiv.org/abs/2504.11439v2) supplies the unembedded solid and dashed vector paths.
- [PADME collaboration](https://arxiv.org/html/2505.24797v2), Sections 4.3 and 6–7, especially Figures 17, 23, and 24. Figure 23's local probabilities come from the upper-limit procedure; this replay does not treat them as profile-likelihood measurements.
