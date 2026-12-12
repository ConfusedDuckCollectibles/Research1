# Two solar-neutrino channels are swapped in an exotic-cooling preprint

A reproducibility note on [Martínez-Miravé and Tamborra, arXiv:2611.38165v1](https://arxiv.org/pdf/2611.38165v1). The study uses neutrinos to constrain how much energy hypothetical particles could carry out of the Sun. Its stated input table reverses the numerical entries for two different neutrino channels relative to the cited measurement. The unit powers of ten stay with their original channels. Using the table literally would change both the measured fluxes and how strongly they influence the fit.

| Channel | Preprint Table I | Cited fit, equation (3.3) | Unit multiplier |
|---|---:|---:|---:|
| pp | 5.200 ± 0.100 | 5.941 (+0.024/−0.023) | 10¹⁰ cm⁻² s⁻¹ |
| Boron-8 | 5.941 ± 0.024 | 5.200 ± 0.100 | 10⁶ cm⁻² s⁻¹ |

The source is [Gonzalez-Garcia et al., JHEP 02 (2024) 064, equation (3.3)](https://link.springer.com/content/pdf/10.1007/JHEP02(2024)064.pdf#page=8). The matching beryllium-7 central value and upper error identify the same fit. Equation (3.3) conditions on the solar luminosity constraint; choosing a flux likelihood independent of that constraint for an exotic-loss fit is a separate modeling question. The audit compares the printed rows to their cited source, not the merits of the source likelihood.

The printed centers differ from the cited ones by **−12.47% for pp** and **+14.25% for boron-8**. At the source central values, the two terms alone would add **1,008.17** to the preprint’s stated diagonal chi-square if evaluated against the printed inputs. This is an absolute objective contribution at those predictions, not a change in the profiled objective or a measure of detection significance.

There is also a direct check on the forecast wording: the preprint describes 2% future boron-8 precision as an improvement. The stated boron-8 input already has 0.40% fractional uncertainty as printed; the cited boron-8 measurement has 1.92%. In neither comparison is 2% a tightening of that individual term. This does not determine the joint effect of changing all terms.

**What this establishes:** Table I cannot be used as a faithful transcription of its cited inputs. **What it does not establish:** whether the internal stellar-model run used those incorrect inputs or merely printed them incorrectly, a revised cooling bound, or the detectability of any particle. Resolving the numerical bound requires the fitted input vector and calibration run, not substituting two numbers into the published contour.

## Replay

Run `python3 check.py`. The test uses only the standard library and the numerical entries above. The only input data copied are the factual table values; no article text, figures, or model files are redistributed. AI-assisted research, not externally peer reviewed. Sources inspected in their PDF forms and against the preprint HTML.
