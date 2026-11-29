# A pulsar-timing source ranking changes after a data correction

**Result.** At the same published model priors, the 30-bin NANOGrav Hellings–Downs spectrum no longer ranks a first-order phase transition ahead of an environmental black-hole-binary turnover when the sampler-corrected data release is used. The result is a comparison of two specified templates on compressed data. It does not identify the source of the gravitational waves, and it does not challenge their detection.

## What changed

Xu, Zhang and Guo's [July 2026 analysis](https://doi.org/10.3390/sym18071169), Table 1, reported a log Bayes factor of 4.94 for its phase-transition template against a fixed circular-binary power law, versus 3.87 for its environmental binary model. The implied direct odds multiplier was about 2.9 for phase transition versus environmental turnover. The paper used NANOGrav's [v1.1.0 compressed spectra](https://doi.org/10.5281/zenodo.10344086). NANOGrav's [August 2026 release](https://doi.org/10.5281/zenodo.21844115) reports corrected free spectra following a parallel-tempering sampler bug. See [NANOGrav's separate astrophysical population erratum](https://doi.org/10.3847/2041-8213/ae8764); that erratum did not test the Xu et al. template comparison reported here.

We recomputed the published source templates and prior ranges with two independent numerical integrations. The spectral compression, same observations, model priors, and known limitations of multiplying per-bin marginal densities are retained. All logarithms of evidence differences in the table are natural logs. The last column compares physical templates directly.

| HD-only calculation, all 30 bins | Free slope vs fixed | Environmental vs fixed | Phase transition vs fixed | Phase transition vs environmental |
|---|---:|---:|---:|---:|
| Xu et al. Table 1, original release | +5.73 | +3.87 | +4.94 | +1.07 |
| Original release, independent replay | +5.71 | +3.88 | +4.91 | +1.04 |
| Original release, lower grid standardized to −9, endpoint interpolation | +5.75 | +3.93 | +4.93 | +1.00 |
| Updated release, low-end endpoint interpolation | +2.58 | +2.59 | +0.97 | −1.62 |
| Updated release, lower-end Ceffyl-style nearest-grid lookup | +2.58 | +2.59 | +0.97 | −1.62 |
| Updated release, unchanged published out-of-grid floor | +50.41 | +48.08 | +46.09 | −1.99 |

The direct phase-transition-to-environmental multiplier changes from about **2.8 to 0.20** under the endpoint comparison, about a fourteen-fold swing. It is not a probability of either physical source. Restricting the old product to the new grid before applying the same endpoint treatment changes the old ranking very little, so the reversal is not just a difference in the grid ranges. This is a comparison of released products; it does not isolate the sampler patch from other differences in how their densities were generated. Updated HD extraction with monopole, dipole and common-red terms yields a direct log ratio of −1.30 under endpoint interpolation. This is a same-data nuisance sensitivity, not independent confirmation. The updated HD-only endpoint analysis's environmental comparison versus fixed falls from +2.59 to +0.49 when bin 1 is withheld. The original product already preferred the environmental template over the phase-transition template using only the first 5, 10 or 14 bins (direct log ratios −0.62, −0.34 and −0.72). These subset checks are diagnostic, not independent replications or preselected hypothesis tests.

## Why the huge floor-based values are not strong source evidence

The [published reproducibility archive](https://github.com/HKUST-AARON/nanohertz-gwb-model-comparison-repro/releases/tag/v1.0.5-data-only) sets model predictions outside the downloaded grid to a single global minimum log density. The updated grids start at log10 Fourier residual amplitude −9 instead of −15.1 for the original HD-only product. At high frequencies, even an ordinary weak signal can predict a value below −9. The current [Ceffyl implementation](https://github.com/astrolamb/ceffyl/blob/main/ceffyl/Ceffyl.py) uses the lowest tabulated density for predictions below the grid instead. That continuation is an approximation, not a measurement of the missing tail.

The fixed power law gives rho(30 f1) = rho(f1) × 30^(−13/6). Requiring rho(30 f1) to be inside the updated grid forces log10 rho(f1) ≥ −5.79957. The updated first-bin KDE mode is −6.51225. This cutoff would force roughly **5.16 times** the first-bin amplitude favored by that bin alone. In the actual updated last-bin KDE, the value at −9 is about −0.74 in log density and its maximum is +0.12. The published fallback gives about −35.35 an arbitrarily small step below the grid. The artificial jump and the model's incompatible amplitude requirements explain why mechanically transferring that floor to the updated grid can make all flexible templates look overwhelmingly preferred to the fixed comparator. This behavior is a property of the compressed calculation, not a discovery of new physics.

## A separate issue in the published bin-withholding check

The published script computes Fourier bin width as the minimum retained frequency *after* masking. These are the original timing data and Fourier basis, so removing bin 1 should not change the native width from f1 to 2f1. The implemented shift multiplies modeled residual amplitudes by √2 in the retained bins, changing which physical amplitudes fall under the same fixed priors. In the original data, for a free-slope law versus the fixed law after dropping bin 1, we obtain +3.64 with the width reset (published Table 4: +3.56) versus +2.47 retaining the native width. Dropping the first three bins gives +3.62 versus +1.58. The corresponding environmental and phase-transition contrasts change little on those old-data masks. This is a specific robustness correction, not the cause of the full-spectrum ranking reversal.

## Reproduce

Download the two public archives at the Zenodo links above. Check MD5 `e6f1630bdd85da9f942e014846f0706c` for `NANOGrav15yr_KDE-FreeSpectra_v1.1.0.zip` and `b18bfd6fcfa310b7b9f9f0b4293eaefe` for `ceffyl_data.zip`. Extract the original under `old/` and the updated archive in the current directory. The updated HD-only directory name in the downloaded zip ends with a space.

```sh
python replay.py 18 nearest 'ceffyl_data/30f_fs{hd}_ceffyl ' 'old/ceffyl_data/30f_fs{hd}_ceffyl'
python replay.py 19 floor 'ceffyl_data/30f_fs{hd}_ceffyl ' 'old/ceffyl_data/30f_fs{hd}_ceffyl'
python replay.py 18 common 'old/ceffyl_data/30f_fs{hd}_ceffyl'
python replay.py 18 mask-df 'old/ceffyl_data/30f_fs{hd}_ceffyl'
c++ -O3 -std=c++17 independent.cpp -o independent
./independent 120 'ceffyl_data/30f_fs{hd}_ceffyl ' 'old/ceffyl_data/30f_fs{hd}_ceffyl'
```

The Python program uses two scrambled Sobol integrations, NumPy and SciPy. `clip` uses linear interpolation and endpoint continuation, `nearest` uses a nearest-grid lower endpoint with a hard upper cutoff, `common` retabulates the older densities to the updated grid and uses linear endpoint continuation, `floor` uses the published out-of-grid fallback, and `mask-df` additionally tests the published reset of bin width on the masked fits. The C++ program independently reads the native arrays, builds model powers in SI units, and uses Gauss–Legendre quadrature. Its two blocks are endpoint interpolation and a hard rejection outside both boundaries; hard rejection is a separate boundary stress test, not the published finite floor. Coarse Gauss–Legendre estimates in the hard-rejection block are sensitive to discontinuities; use the Python floor calculation for the reported floor row. Row numbers 1/2/3 are free slope, environmental and phase transition, respectively; columns retain all bins or drop the first 1/2/3/5.

**Scope and review.** Independent computational methods here both use the same public marginal densities. They do not restore cross-bin covariance, refit pulsar noise, reanalyze timing residuals, or use a second telescope array. NANOGrav's own [spectral reconstruction](https://doi.org/10.3847/2041-8213/ae7086) and [chromatic-noise analysis](https://arxiv.org/abs/2606.28554) illustrate why choices about the timing analysis matter. Cite the data release, [NANOGrav's GWB detection paper](https://doi.org/10.3847/2041-8213/acdac6) and [Lamb et al.'s rapid refitting method](https://doi.org/10.1103/PhysRevD.108.103019) when using these products. This is an AI-assisted independent reproducibility note, not peer reviewed or endorsed by the original authors. It contains original code and does not redistribute the input data or anyone else's code.
