# The published glacier calibration scripts score all three data streams in both stages

**Finding.** The [released Hintereisferner calibration code](https://doi.org/10.5281/zenodo.21810196) scores mass balance, reflected sunlight (albedo), and snowline observations in **both** Bayesian stages. Section 2.4.4 of the [paper](https://doi.org/10.5194/tc-20-7397-2026) describes using mass balance and albedo in the first stage and snowline data in the second. The difference matters: a design meant to learn from one group of observations and then update on another can instead give the same observations influence at both steps. This is a reproducibility finding about the public code, not a revised projection of glacier loss.

## What the code does

Both stage scripts register three observed `Normal` variables in a PyMC model. Each then adds one `Potential` (an extra term in the log density). The first adds 0.9 times the standardized mass-balance score and 0.1 times the standardized albedo score. The second adds the mean raw snowline log score. The potential **adds to** the usual observed-variable log likelihood; it does not replace it. This follows from [PyMC 5.10.3 source](https://github.com/pymc-devs/pymc/blob/v5.10.3/pymc/model/core.py#L675-L731), the version named in the archive's environment record. The relevant released code is [stage 1, lines 183–216](https://github.com/Richteny/cosipy_test_space/blob/8805f26b32f6d06dfb3709c87329aee37463d336/emulator_firststage_mcmc.py#L183-L216) and [stage 2, lines 171–208](https://github.com/Richteny/cosipy_test_space/blob/8805f26b32f6d06dfb3709c87329aee37463d336/emulator_secondstage_mcmc.py#L171-L208).

A minimal replay compiles the released factor blocks with synthetic predictions, keeping the 1/58/98 data-stream sizes. It moves the prediction for one stream at a time from zero residual to one standard deviation away, with fixed errors and unit score-normalization scales. The changes in log density are:

| Perturbed stream | Stage 1: full / extra term alone | Stage 2: full / extra term alone |
|---|---:|---:|
| Mass balance | −0.95 / −0.45 | −0.50 / 0 |
| Snowline | −29.00 / 0 | −29.50 / −0.50 |
| Albedo | −49.05 / −0.05 | −49.00 / 0 |

These numbers are **illustrative log-score changes**, not estimates of the actual glacier data's relative weights. The more general result is unconditional on those illustrative scales: in stage 2 the snowline likelihood sum appears with coefficient \(1+1/58\), and the raw likelihood sums for mass balance and albedo remain present. The article says the first-stage posterior was used to inform second-stage priors. Thus, if these scripts generated those draws, the second stage does not represent an update on new snowline data alone; the starting distribution already incorporates observations that are then scored again, including snowlines.

An additional version check: the paper uses May–September for the added ablation-season error. Stage 1 labels May as summer, but stage 2 labels May as winter, bypassing that added error for **7 of 58** released snowline observations and **9 of 98** released albedo observations in the final stage. This statement concerns the scripts' classification, not which season is physically correct. The data were counted from the archive's snowline CSV and albedo NetCDF time coordinate.

## Reproduce

```sh
curl -fL 'https://zenodo.org/api/records/21810196/files/cosipy_test_space-v1.1.0.zip/content' -o cosipy.zip
python verify.py cosipy.zip
# Optional: install pymc==5.28.5 and netCDF4 in your own environment.
python verify.py cosipy.zip --pymc
```

The first check pins the archive by SHA-256, inspects executable statements using token and AST checks, and counts the snowline dates. The optional test runs the original likelihood-construction blocks with synthetic inputs in PyMC 5.28.5 and counts the NetCDF May observations. The older declared PyMC implementation was independently inspected for additive log-density semantics. No authors' code or data files are redistributed here.

**Limitations.** The released scripts are not proof of which exact code generated the authors' archived run. The paper says large simulation outputs are available on request; the cited archive does not include the fitted emulator or sampled chains needed to recover the actual posterior. This audit does not determine the change in historical mass balance, the reported posterior interval, or sensitivity to the selected weather correction. The decisive follow-up is publishing the original run configuration and draws and replaying both the released target and a likelihood containing only the stated terms. General problems with interpreting weighted/composite Bayesian scores are established in [Ribatet, Cooley & Davison (2012)](https://www3.stat.sinica.edu.tw/statistica/j22n2/j22n217/j22n217.html); our finding is the release-specific presence of the extra observed terms. AI-assisted analysis; not externally peer reviewed.
