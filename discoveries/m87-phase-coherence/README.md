# What would distinguish an M87 jet clock from a wobble?

M87's jet swings on approximately a decade timescale. A fixed clock would be consistent with precession driven by the spinning black hole; a correlated, damped oscillation could look much the same for a few cycles. We fit both, plus a noise-only alternative, to the released radio position angles and ask which gets the next segment right. **The record is more persuasive against the tested noise-only models than against a damped oscillation.** A new observation around the late 2020s is useful, but the predicted angles overlap too much for one ordinary observation to settle the question.

This uses [Cui et al., Nature 2023](https://doi.org/10.1038/s41586-023-06479-6), Figure 2 source workbook, and addresses the ambiguity raised by [Van Gerpen, Bambic & Liska, arXiv:2612.06406v1](https://arxiv.org/abs/2612.06406v1). Their simulations show that stochastic variations can mimic a periodic signal in short windows. Our models are statistical alternatives for the **observed angles**, not fits of their simulations and not measurements of black-hole spin.

## Tests

- **R:** a stationary correlated noise process and measurement noise. We try an exponential and a smoother Matérn-3/2 covariance.
- **P:** R plus a sinusoid with one fixed phase across the record, integrating over unknown sine/cosine amplitudes.
- **Q:** R plus a Gaussian oscillator with the same period and amplitude priors, but a finite correlation time of half, one or two periods. The underlying phase can decorrelate. This alternative need not represent a particular GRMHD mechanism.

The inference averages likelihoods over explicitly enumerated grids: 5–25-year periods spaced logarithmically; four oscillator amplitudes; and common regular-noise amplitudes, correlation times and extra scatter. A weak common angle prior and a static band-offset prior are integrated with the Gaussian covariance. A correlated annual error covers same-year measurements in the two bands; we also test larger measurement errors. We use the published yearly stacks as the primary data and separately rebin the individual epochs by band and calendar year. Rebinning changes the reduction, not the underlying observational sample. Some pre-2006 images had poorer quality, as Cui et al. note.

FITS images are not needed for this replay. A separate weighted fit of the published cone geometry recovers 11.27 years for the 2006–2022 series; the sinusoid fit gives 11.38 years. The difference between the fiducial projected cone and its first-order sinusoid stays under 0.154° over a full phase cycle. The independent Gaussian conditional-density identity is also checked in [check_geometry.py](check_geometry.py).

## Historical holdout and future measurement

Across eight configurations, natural-log marginal-likelihood differences for the coherent model were:

| Comparator | Full data, P minus comparator | Held-out blocks, P minus comparator |
|---|---:|---:|
| Correlated noise only (R) | +0.99 to +3.77 | −0.58 to +2.87 |
| Damped oscillation (Q) | +0.15 to +1.15 | −0.46 to +0.77 |

The full-record ratios against damping are only about **1.16 to 3.16**, conditional on these model grids. Some holdouts slightly favor damping or red noise. In particular, the late holdout is sensitive to how the individual epochs are binned. We do not pool the overlapping holdout blocks. [The summary script](summary.py) reads the archived output and recreates the numerical ranges.

The three chronological holdouts train before 2013, 2016 and 2018 respectively; scores are joint predictive log densities for the held-out portion, not fits to individual points or an independent newly collected third cycle. The peak agreement is a consistency check, not proof of a clock or of frame dragging.

We then asked which future **single** yearly 43 GHz position-angle measurement would distinguish the models most, given a formal 1.5° error before the sensitivity scales. The score is the Jensen–Shannon divergence between the two predictive angle distributions with equal model weight, a maximum of log(2) = 0.693 nats for disjoint predictions. These are forecasts **conditioned on observations ending in 2022**. They should be updated before committing telescope time if additional comparable data exist.

Among annual opportunities from 2027.5 to 2033.5, all tested configurations put the most informative single measurement at **2027.5 or 2028.5**. The expected information against Q ranges from **0.009 to 0.061 nats** across the sensitivity analysis, less than one-tenth of the maximum information from a single perfectly discriminating observation. For the baseline post-2006 dual-band exponential-noise model at 2028.5, the central 90% prediction is **280.88°–290.15°** for P and **281.13°–293.80°** for Q. These are predictive intervals for a noisy annual measurement, not uncertainty intervals for the common mean angle. The overlap is why a well-matched multi-season series matters more than one point.

We did not measure a new epoch. A comparable test uses the same observing band and jet radii (approximately 0.7–3 mas), plus a documented beam and stacking convention. NRAO’s [completed observation schedule](https://www.vlba.nrao.edu/astro/schedules/dyndone.html) lists February 2025 M87 observations under BP262, but we did not establish a released, compatible position angle for them. Raw scheduling alone cannot validate the forecasts.

## Replay

Download the [primary source workbook](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-023-06479-6/MediaObjects/41586_2023_6479_MOESM3_ESM.xlsx) as `cui-source.xlsx`; its checksum is in [inputs.sha256](inputs.sha256). No source workbook, images or observations are redistributed here. With Python, NumPy 2.x, SciPy and openpyxl installed, run `python check_geometry.py` and `OPENBLAS_NUM_THREADS=1 python time_models.py`. The grid replay may take a few minutes. [Model output](results-final.txt) records all configurations.

This is a finite-grid, AI-assisted sensitivity analysis, not an exhaustive model comparison, new calibrated observation, or peer-reviewed determination. The reported evidence depends on the noise and coherence priors, time span, binning and measurement assumptions.
