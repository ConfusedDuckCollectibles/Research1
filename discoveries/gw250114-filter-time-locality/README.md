# How much later waveform data enters the near-merger black-hole residual?

In the released maximum-posterior waveform for GW250114 as projected onto the Hanford detector, suppressing only input later than about **3.35 ms after the reference peak** changes the near-peak output of the three-mode rational filter by **68% of the full output's window norm**. Suppressing input after about 6.69 ms changes it by 28%. This measures how the processing depends on later samples. It is not a percentage of energy emitted after merger and does not imply any signal propagates backward in time.

## What the comparison tests

[Lu et al.](https://doi.org/10.1038/s41586-026-10696-0) reported a non-quasinormal residual in GW250114 after removing the dominant quadrupolar mode and its first two overtones. [Dyer et al.](https://doi.org/10.1103/xftt-2n6t) and subsequent [light-ring modeling](https://arxiv.org/abs/2610.25176) give competing interpretations. In particular, the light-ring work already shows analytically that a rational filter can redistribute later waveform information. The contribution here is to **measure that dependence directly on the released Hanford reference waveform**, with a second numerical implementation and a small set of independent numerical-relativity simulations.

We use the [published waveform display data](https://zenodo.org/records/20017347) and the matching maximum-posterior mass and spin from the [parameter-estimation release](https://zenodo.org/records/16877102): detector-frame remnant mass 67.92799 solar masses, dimensionless spin 0.672509. One remnant-mass time unit (M below) is 0.334579 ms. The original three-mode filter's peak-time correction is 8.337266 M, matching the archive's two time grids. The replay reproduces the released filtered **reference waveform**, near the strain peak (−12 to +28 M), to 0.51% relative L2 error without optimizing a new alignment, phase, or amplitude. This is the published plotted NRSur signal, not raw detector strain.

## Results

The input is split into an earlier and later part using a cubic smoothstep centered at the chosen cutoff. The primary transition spans four mass units. Both parts are passed through the same filter, keeping its masses, mode list and time correction fixed. The reported percentage is the norm of the resulting late-input contribution divided by the norm of the full filtered waveform, evaluated on −7.5 to +7.5 M (about ±2.51 ms).

| Cutoff from strain reference peak | Effect of removing later input | Range over tested transition widths |
|---|---:|---:|
| +5 M (1.67 ms) | 78.9% | 77.5–79.5% |
| +10 M (3.35 ms) | 68.1% | 66.8–68.7% |
| +20 M (6.69 ms) | 27.6% | 27.5–27.9% |
| +30 M (10.04 ms) | 5.3% | 5.2–5.5% |

Replacing deletion with a **10% increase** of the same smoothly selected late samples changes the near-peak waveform by one tenth of the respective value, by linearity. As an illustrative shape check, a simple unweighted exponentially damped sinusoid fit on −7 to +40 M gives angular frequency 0.384/M in the full replay, and 0.403/M after the 10% increase beyond +10 M. The fit is not the paper's noise-weighted inference and these changes are not estimates of instrument or waveform-model uncertainty.

We rechecked the +10 M cutoff on seven distinct SXS simulations spanning remnant spins 0.494–0.951, this time using the wider mode filter and Bondi news analyzed by the light-ring study. The corresponding near-peak changes are approximately 50–81%. Two resolutions of SXS:BBH:0305 and two extrapolation orders for SXS:BBH:1124 gave close agreement. These simulations were a small diagnostic set, not a population estimate.

## Independent replay

The same filter is evaluated by multiplication in the Fourier domain and by integrating a backward exponential recurrence in the time domain. For one complex frequency with negative imaginary part, ω, the recurrence implements

```
R[z](t) = z(t) + 2 Im(ω) ∫_{t}^∞ exp(i conj(ω) (u-t)) z(u) du.
```

The published low-frequency correction is subsequently applied as a constant time shift. With eightfold numerical interpolation the two implementations agree to about 0.016% of the released waveform norm over the replay window, and to about 0.018% of the near-peak output norm for the +10 M component. Interpolation improves numerical quadrature; no new data are inferred between the samples. This verifies that the effect is not an FFT wraparound error.

Run in the project directory with Python 3.12, curl and the dependencies from `requirements.txt`:

```sh
python -m pip install -r requirements.txt
python fetch.py
python event.py
python time_domain.py Lev5:Strain_N2.h5 Lev4:Strain_N2.h5 high/Strain_N2.h5 high/Strain_N3.h5 0178/Strain_N2.h5 2089/Strain_N2.h5 2099/Strain_N2.h5 2483/Strain_N2.h5 3927/Strain_N2.h5
```

`fetch.py` verifies SHA-256 checksums against [the pinned manifest](sources.tsv). See [event replay](gw250114.out) and [simulation summary](sxs.tsv).

**Scope:** A late-input deletion is a sensitivity test, not a physical waveform, and two coherent contributions can cancel. The L2 ratios are not power fractions. This test does not reassess the published detection significance, locate a physical emission surface, or distinguish general relativity from an alternative. It does show why labeling the time of a filtered residual is not the same as independently localizing its waveform information in time. The remaining physical tests should compare forward models under identical conditioning or work directly with the unfiltered likelihood. AI-assisted research; not externally peer reviewed.
