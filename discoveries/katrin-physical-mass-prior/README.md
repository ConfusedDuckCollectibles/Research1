# How much does the mass prior matter in the KATRIN reanalysis?

**Result.** With the same data and spectral models, switching from a prior uniform in the physical mass to one uniform in its square moves the 90th posterior percentile up by about **0.10 eV** in both published models. It reduces the posterior probability below 0.10 eV from **23% to 4%** in the broader fit and from **18% to 3%** in the near-endpoint fit. A separate calculation from the paper's figures reproduces both results.

This is a sensitivity analysis of one Bayesian preprint, **not a new neutrino mass measurement or a revision of KATRIN's official upper limit**.

## What changed (and what didn't)

[Alvarez, Carullo and De Bortoli, arXiv:2612.15661v1](https://arxiv.org/abs/2612.15661) fit KATRIN electron-spectrum data with two physical-mass models (Sections V–VI; Figs. 5–7). Model 2 uses the broader range within their analysis; Model 3 keeps measurements near the endpoint to reduce sensitivity to electron scattering. The article illustrates two priors: uniform mass from 0 to 1 eV, and a half-normal with 1 eV scale restricted to the same interval. Those priors are similar in the mass range favored by the original fit.

We change only the mass prior, not the likelihood, data selection, or other parameters' priors. On this same support a prior uniform in the square of the mass has density proportional to twice the mass, so each published draw receives a weight of twice its mass. The half-normal sensitivity uses a weight proportional to exp(−m²/2), with mass in eV. Uniform squared mass is an alternative convention, not a premise that it is the correct prior. [Earlier KATRIN work](https://doi.org/10.1038/s41567-021-01463-1) discusses this parameterization in a different analysis; the new numbers below apply to these two published fits.

| Fit | Prior | 90th posterior percentile | Posterior probability below 0.10 eV |
| --- | --- | ---: | ---: |
| Model 2, broader range | Uniform mass | 0.547 eV | 22.7% |
| | Truncated half-normal | 0.529 eV | 23.9% |
| | Uniform squared mass | 0.649 eV | 4.1% |
| Model 3, near endpoint | Uniform mass | 0.559 eV | 18.4% |
| | Truncated half-normal | 0.539 eV | 19.4% |
| | Uniform squared mass | 0.657 eV | 3.1% |

The broader and near-endpoint fits still agree closely on the upper quantile under each prior. The larger change is **which prior is used**, not whether the fit includes the farther-from-endpoint measurements. This is narrower than saying the experiment is prior-driven: other spectral parameters, other data releases, and prior families beyond these three were not tested here.

The table uses the percentile of the posterior measured up from zero, not a shortest/highest-density interval. The independent [KATRIN collaboration result](https://doi.org/10.1126/science.adq9592) for its first five campaigns is a **90% frequentist confidence limit of 0.45 eV** under its own procedure. That limit need not coincide with these Bayesian percentiles. Their difference does not by itself show which analysis has better coverage or less bias.

## Verification and replay

- **Primary replay:** 12,000 numerical draws per model, four chains with 3,000 rows each, from the authors' linked repository at the commit below. Each chain's flat-squared 90th percentile exceeds every chain's flat-mass 90th percentile in its model. The weight-concentration effective sizes are about 7,988 and 8,407 out of 12,000; these are diagnostics for weight concentration only, not effective sizes corrected for MCMC autocorrelation. The archived draws and model files were read, not refitted.
- **Separate figure replay:** extract the embedded histograms in Figs. 5a and 6a, use each axis's own calibration, and integrate bin heights with analytic weights. Independently integrate pixel columns as a check against that bin approximation. Both approaches recover all six percentiles within about 0.003 eV of the draw-based values. Approximate bounds allowing arbitrary within-bin placement and ±2 pixels of height error leave the two uniform-prior quantile ranges disjoint in both models.

Run the draw check with Python 3 standard library only. The script hashes the files and reads the indicated little-endian numeric column as bytes; it never imports or invokes a pickle deserializer. Do not open the archives with a program that executes pickle instructions.

```sh
src=https://raw.githubusercontent.com/sequi76/katrin_analysis/1dc796b6db48f0cc780c60decf510e476e3471e2/Probabilistic_Model
curl -fLsS "$src/Results/fit_Model_2.pkl" -o model2.pkl
curl -fLsS "$src/Results/fit_Model_3.pkl" -o model3.pkl
python draws.py model2.pkl model3.pkl

# Optional figure cross-check, requires PyMuPDF and Pillow:
curl -fLsS https://arxiv.org/pdf/2612.15661v1 -o paper.pdf
python read.py paper.pdf
```

PDF SHA-256 used for the figure cross-check: `9464bc5b24974759ecd86280586e4aab320471ca45b3ba8008d32a4e757801ea`. The script pins the two draw file hashes. No archives, original figures or third-party code are redistributed here.

Independent AI-assisted analysis; not externally peer reviewed.
