# Does each JWST transit support sulfur dioxide on L 98-59 b?

**The combined spectra favor the predicted sulfur-rich shape, but that agreement hides sensitivity to how the four visits are processed.** An independent replay of the four current public JWST archive time series finds most of its positive signal in the second visit and a negative fitted amplitude in the third. In contrast, digitizing the paper's Eureka! plot gives a small positive amplitude for the third visit. Neither approach supplies new observations or confirms a volcanic atmosphere.

## Results

| Input and calculation | Four visits | Without visit 2 |
|---|---:|---:|
| Published Eureka! visit spectra digitized from Figure A1 | 0.965 ± 0.317 | 0.755 ± 0.366 |
| Public JWST Stage 3 extractions, spectral contrast with detector-specific trends | 1.030 ± 0.301 | 0.241 ± 0.360 |

The number is the fitted amplitude of the predicted 98%-SO₂ template relative to that template's original strength. Zero means no matched shape and one means its predicted strength. These are **conditional standard errors**: the plot replay treats paper wavelength-bin errors as diagonal; the archive replay uses five-minute time-block errors and combines the detectors and visits by inverse variance. The two estimates use the same original observations; they are not independent data.

- With one offset per detector, the published 218-bin combined Eureka! spectrum has χ² 197.84 for a flat line and 188.62 for the figure-derived fixed-strength template, close to the authors' 189.0 with their native template. This checks wavelength and depth calibration without fitting the template to the data. The equivalent matched-template amplitude is 1.019 ± 0.336 with diagonal errors. The combined FIREFLy spectrum gives 0.944 ± 0.328 under the same assumptions.
- In the matched archive replay, visits 1–4 give amplitudes 0.924, 2.842, −1.581 and 0.793. Withholding visit 2 gives roughly −0.09 to +0.69 standard errors across two transit geometries, two NRS1 trend orders and four time-block choices; a single observation thus matters far more there than it does in the plot replay. A negative amplitude is an anti-match, not negative atmospheric abundance.
- Removing the 3.90–4.50 μm band from the published combined reductions lowers the matched score from 3.04 to 0.86 standard errors in Eureka! and 2.88 to 1.44 in FIREFLy. This is consistent with the paper identifying the 4 μm region as important. It is not a test of evidence for SO₂ against every alternative absorber or of the paper's reported Bayes factor.
- Adding one known template amplitude into each existing archive light curve recovered the addition to within 0.00004 amplitude units across 48 fit settings. This checks that the estimator transmits the target signal; it does not rule out contamination or validate the noise model.

## Methods and limits

[Original paper](https://doi.org/10.3847/2041-8213/adaf22) · [Published spectra](https://zenodo.org/records/14676143) · [Pre-observation template, Seligman et al. Fig. 7](https://arxiv.org/html/2311.01187v1#S4.F7) · [MAST Program 3942](https://doi.org/10.17909/3g7x-b466).

The archive replay starts from observatory Stage 3 x1dints fluxes, not uncalibrated detector ramps. It bins normalized flux in 0.04 μm wavelength bins, projects out the mean detector response, and weights the contrast by out-of-transit adjacent-difference noise. Fits use an approximate small-planet transit shape, a free linear NRS2 trend, and a linear or quadratic NRS1 trend. The main comparison uses shared approximate geometry, quadratic NRS1 and the original 640-integration cut only for NRS2 visits 2 and 4. The archive extraction and nuisance models are not identical to Eureka! or FIREFLy; the difference cannot be attributed to a specific step. Figure A1 digitization is approximate, not a reconstruction of the authors' original per-visit likelihood. None of the contrasts demonstrates temporal variability, rules out a steady atmosphere, or measures tidal heating.

## Replay

Requires Python 3.11+, NumPy 2+, SciPy, Pillow, curl, Bash and about 1.5 GB of temporary space. Run `bash run.sh` from this directory. It verifies the published source bytes and uses conditional requests for the four archive FITS files (about 5.25 GB total). It fetches one at a time, retains the small binned light-curve products, and deletes the downloaded FITS copies after extracting them. `matching.py` prints the main archive sensitivity table; `figcheck.py` and `validate.py` replay the plot and injection checks.
