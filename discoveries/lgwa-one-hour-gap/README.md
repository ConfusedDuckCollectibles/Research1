# A one-hour lunar observing gap depends on when it falls

**In a GW250114-like screening model, most isolated one-hour gaps barely change localization, but losing the last hour can enlarge the predicted area by 16–22% when arrival time and phase are both unknown.** With arrival time alone free, the largest increase is just 3–4%. This is a model sensitivity test, not a reanalysis of a lunar observation or the mission's full Bayesian simulations.

[Tissino et al. (2026)](https://doi.org/10.1038/s44453-026-00058-5) argue that short Moonquake-related gaps mainly reduce signal strength rather than the orbital information available for localization. Their article also warns that a simple Fisher approximation can miss the absolute localization area. We used the [public detector noise curves](https://github.com/jacopok/lgwa-response/tree/06c347c2c6bd321e67ba4c7489597774aea5e0c1/src/lgwa_response/data), the paper's injected chirp mass, sky position, epoch and frequency band, and hourly [NASA/JPL Horizons](https://ssd.jpl.nasa.gov/horizons/) Moon-center positions in the Solar System barycentric frame. The waveform model is a leading-order inspiral with a constant antenna response.

## Results for the 0.027–3 Hz band

Values are **area after the gap ÷ area with no gap**, so 1.22 means 22% larger. Isolated gaps are sampled every five minutes plus a gap ending at the top of the observed band. For the repeated gap, the same one-hour interval recurs every 24 hours; its phase is swept by the minute. It is a stress test, not an assumption about Moonquake timing.

| Fitted nuisance parameters | Largest single gap ratio, Nb / Si | Median daily-gap ratio, Nb / Si | Largest daily-gap ratio, Nb / Si |
| --- | ---: | ---: | ---: |
| Arrival time | 1.044 / 1.033 | 1.042 / 1.042 | 1.090 / 1.079 |
| Arrival time and phase | 1.217 / 1.159 | 1.040 / 1.041 | 1.265 / 1.206 |
| Arrival time, phase and chirp mass | 1.114 / 1.091 | 1.042 / 1.042 | 1.159 / 1.136 |

The largest single gap in each of these rows ends at the end of observation, about 1.84 minutes before merger in the Newtonian time mapping. With just time free, 95% of all scanned isolated gaps have area ratio below 1.001 for both curves. Lowering the cutoff to 1 Hz gives worst single-gap time-only ratios of 1.034 and 1.023. The ratios compare the gap to the no-gap curve **within** each model; more nuisance parameters can increase the baseline uncertainty without increasing the gap-to-baseline ratio.

## Why duration and signal strength aren't enough

At first order the angular phase derivatives are proportional to frequency times the projected Moon position. The time derivative is also proportional to frequency. If only time is marginalized, the angular information is therefore proportional to the **unnormalized centered scatter** of projected positions under weights proportional to f² times the local contribution to SNR². This is the discrete version of the frequency-squared factor in the paper's derivation, rather than its SNR-only weighting proxy. With the SNR-only proxy, the worst isolated ratio in the full band is just 1.007 for Nb and 1.004 for Si.

The effect of removing a gap has two terms, even with time as the only nuisance. Let the full weights sum to one, p be the gap's share of weight, Cg the normalized covariance within the gap, and µg−µ the difference between the gap and full weighted centers. The retained, unnormalized scatter is the full scatter minus

```
p Cg + [p/(1−p)] (µg−µ)(µg−µ)ᵀ.
```

Thus a very short segment can have little internal curvature but still matter because of where it is relative to the rest of the weighted orbit. Conversely removing a concentrated burst can change the *normalized* covariance in the opposite direction from the weight loss. In the full-band Nb time-only result, the last hour contains 47.35% of the derivative weight. Using only the weight loss while freezing the normalized covariance would predict a 1.90 ratio, not the actual Fisher ratio of 1.044. With a phase nuisance the time and sky terms are projected jointly, changing this cancellation.

## Scope and replay

This is a Doppler-phase, local Gaussian approximation with log-frequency integration and no surface antenna modulation, response calibration, simulation posteriors, or actual instrument outages. The model does not determine a mission requirement or invalidate the article's qualitative scaling. It isolates a late-gap and nuisance-parameter dependence worth testing in the full inference.

Run `python3 getorbit.py` and `OPENBLAS_NUM_THREADS=1 python3 gap.py` (NumPy and SciPy). The code checks the worst-gap result by direct refitting on the retained observations rather than reusing removed-moment arithmetic. Doubling frequency resolution from 250,000 to 500,000 samples leaves the isolated full-band ratios stable to better than 0.000001; the printed [fine-grid log](fine.txt) documents the daily-gap checks. See [baseline output](results.txt).
