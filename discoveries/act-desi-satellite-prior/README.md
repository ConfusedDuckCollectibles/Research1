# What drives the ACT × DESI filament-lensing tension?

**About 79% of the posterior tail behind the headline 3.1σ tension comes from just the 10%–12% satellite-fraction band.** That band is only a tenth of the adopted 10%–30% uniform prior. Using the joint curve in [Lee & Hadzhiyska, arXiv:2612.16156v1, Figure 3(a)](https://arxiv.org/abs/2612.16156v1), we reproduce the stated result and quantify which assumptions move it. This checks the **model comparison**, not the detection of an elongated lensing signal itself.

The authors stack ACT microwave-background lensing around 5.3 million bright DESI galaxies, lining each patch up with its galaxy-inferred filament direction. The measured quadrupole tells us how much mass signal lines up with those directions. They report a lower signal than their gravity-only mock predicts. The fraction of **satellite galaxies in the sample used to estimate the directions** affects that prediction. It is not the satellite fraction of the galaxies being stacked.

| Treatment of the orienting-sample satellite fraction | Mean data/model amplitude | One-sided tension against amplitude 1 |
|--|--:|--:|
| Uniform 10%–30%, the published prior | 0.789 | 3.06σ |
| Any prior confined to 10%–30% | 0.734–0.879 | At least 2.14σ |
| Any prior confined to an illustrative 16%–20% band | 0.778–0.812 | At least 3.61σ |
| 97.17% weight on uniform 10%–30%, plus 2.83% on uniform 0%–5% | 0.797 | 2.00σ |

The narrower 16%–20% band is illustrative, close to the range marked by the authors’ counts-in-cells comparison across tested cell sizes. That spread is **not** a confidence interval or a hard observational exclusion of low satellite fractions. The final row is a sensitivity scenario, **not** evidence for such a low-fraction alternative. The 2.83% is probability weight assigned to an alternative mock, not a fraction of the observed galaxies. Using a less extreme 5%–10% alternative instead would require about 15.2% weight to reach the same threshold.

The low-fraction alternative changes the tail much more than the central amplitude: it can move the quoted significance from 3.1σ to 2.0σ without making the roughly 20% central deficit disappear. Conversely, if a separate calibration rules out small satellite fractions, the comparison becomes harder to explain within this model. These calculations do not identify whether the discrepancy reflects galaxies’ alignment with the underlying matter, matter redistribution, or another effect. They also do not combine the four nested galaxy samples as independent observations.

## Replay

Download [the version 1 PDF](https://arxiv.org/pdf/2612.16156v1) and run `python3 replay.py 2612.16156v1.pdf` with PyMuPDF, NumPy and SciPy. PDF SHA-256: `1cb696af0b9edb7cec62b1da74a001c56d14d41957f57f9527d95b846f1f308a`. The original figure and maps are not redistributed here.

The script reads the PDF vector path of the joint mean and takes half the width between the upper and lower bands as the conditional standard deviation. Following the paper's equation (9), it integrates the one-sided Gaussian tail for amplitude ≥1 over the specified prior, then expresses that probability as a Gaussian-equivalent significance. It does **not** approximate the final mixture by one Gaussian. The extrema for any prior on a band are the extrema of its conditional tail there: a weighted average cannot exceed those limits. The standardized Gaussian argument is a ratio of affine functions between successive interpolation knots, so checking the knots and band edges suffices for the digitized curve. The separate polygon-midpoint and dense trapezoid calculation gives 3.065σ, against 3.062σ from the plotted mean and piecewise Gaussian quadrature.

The paper says its derived stacks and analysis scripts are available on request; this is a figure-based sensitivity check, not a rerun from maps, mock catalogs, or their joint covariance. AI-assisted independent analysis, not peer reviewed.
