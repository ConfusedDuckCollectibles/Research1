# An assumed sea-level pressure drives much of an Antarctic precipitation attribution

**Finding:** The released fields reproduce a 38.25% precipitation residual over the model's high Antarctic plateau. Changing only the pressure in the authors' temperature-to-humidity conversion from 1,000 to 650 hPa gives a 4.96% residual. A pressure profile based on each grid cell's elevation gives 10.12% instead. Total modeled precipitation is unchanged.

This is a sensitivity of the figure's diagnostic, **not** a new estimate of snowfall, circulation, or ice-sheet stability. Neither 650 hPa nor the height-based profile is presented as the model's actual pressure. Alternative choices for saturation over ice change the partition as well.

## Reproduced input

- [Yun and Timmermann, *Atmospheric stabilization of the East Antarctic ice sheet under warming*](https://doi.org/10.1038/s41558-026-02791-x), Figure 4 and Methods.
- [Original ICCP data and figure scripts](https://doi.org/10.22741/iccp.20260002). Use the PID and 12×CO₂ archives. The original `HotW_Fig4.pro` specifies 1,000 hPa. No third-party input is redistributed here.
- Model fields: `PHIS`, `TREFHT`, `PRECT` and `QREFHT`. The baseline is the full 100-sample PID mean; the hot case uses the final 10 samples. The 49 cells south of 50° S with mean PID height above 3 km span 3,002–3,330 m. Gaussian-area weighting reproduces the paper's rounded 62% thermodynamic / 38% residual partition. The simulated mean precipitation increase in those cells is 0.38156 mm/day.

## Pressure sensitivity

Holding the temperatures, baseline precipitation/specific humidity, time windows, water saturation formula, and mask fixed, the temperature-based component is the product of baseline precipitation divided by baseline specific humidity and the scenario change in the paper's saturation mixing-ratio approximation. We varied only the pressure in that approximation. The residual is the modeled total change minus this component.

| Pressure in diagnostic | Temperature-based share | Residual share |
|---|---:|---:|
| 1,000 hPa, released calculation | 61.75% | 38.25% |
| 700 hPa, constant | 88.24% | 11.76% |
| 650 hPa, constant | 95.04% | 4.96% |
| 620 hPa, constant | 99.64% | 0.36% |
| 600 hPa, constant | 102.96% | −2.96% |
| Standard atmosphere at cell elevation (672–701 hPa) | 89.88% | 10.12% |

A residual crosses zero at about 618 hPa in the constant-pressure test. That value is a diagnostic threshold, **not** a forecast or inferred surface pressure. As context for the bracket, [Dome C radiosondes](https://doi.org/10.1029/2011JD015803) report monthly mean surface pressures near 633–651 hPa; a [Dome Fuji station record](https://nipr.repo.nii.ac.jp/records/4006) reports an annual mean of 598.2 hPa at that higher site. These are present-day local observations, not replacements for the simulated pressure in either run. Using the standard-height pressure *and* an illustrative ice-saturation formula below freezing gives a 30.93% residual, further showing that the partition is not a direct measurement of dynamic circulation. Rates above 100% mean the residual offsets some of the calculated thermal term.

The needed follow-up is the model's surface pressure and humidity/transport output at matching times and elevations; a decomposition of the moisture budget would test convergence directly. This calculation does not undo the reported circulation changes, the precipitation increase, or the coupled or offline ice-sheet outcomes.

## Replay

Extract the authors' PID and 12×CO₂ archives into the same input directory. Then run (Python 3, NumPy, SciPy):

```sh
python replay.py /path/to/input
python independent_check.py /path/to/input
```

The vectorized and independent cell-wise implementations agree on the published, 650 hPa, and standard-height cases. SHA-256 of the archives used: PID `bb2e616b16bf72ea917dd058c8d7d6b8240e796bcc9aed6fae72b7158464b8ac`; 12×CO₂ `5e1c239fd0373235074996b8ed8c0fc50b5e64870eaac9a07a8a1c4859cdef80`.

## Follow-up: the residual can reverse sign without changing the climate simulation

The pressure test above leaves a second assumption untouched: the published temperature calculation divides a **saturation-reference** humidity change by the **simulated baseline** near-surface humidity. Those quantities are not on the same reference scale. In the 49 cells, the ratio of simulated baseline humidity to the 1,000 hPa liquid-saturation reference evaluated at archived temperatures ranges from 2.51 to 4.02 (median 3.44). That ratio is **not** a model relative-humidity estimate: the imposed pressure, phase, and use of time-averaged temperatures make it a diagnostic conversion factor.

Let (P_0,q_0) be the baseline means, (P_1,q_1) the warm-period means, and (s_i) the time mean of the temperature-derived reference at each grid cell. The released recipe assigns (P_0(s_1-s_0)/q_0) to temperature. To test reference normalization alone, rescale the saturation-reference series by (q_0/s_0), so its control mean matches the model by construction. This assigns (P_0(s_1-s_0)/s_0), with no changes to (P,T,q), masks or windows. This tests fractional saturation scaling (as in [Grieger et al.](https://doi.org/10.1175/JCLI-D-14-00787.1)); it assumes the calibration ratio stays constant and is not a reconstruction of monthly humidity. Liquid saturation at 1,000 hPa is intentionally retained in the primary comparison so only normalization changes. The [Murphy–Koop ice-saturation](https://doi.org/10.1256/qj.04.94) and illustrative 650 hPa alternatives are additional sensitivity tests.

An independent check uses no saturation formula: write (P=qM), where (M=P/q) is only an effective precipitation-to-local-humidity ratio. An exact symmetric split at each grid cell gives (Delta P=ar M,Delta q+ar q,Delta M), with bars here denoting arithmetic endpoints. Neither term measures wind or convergence, but together they account for the complete modeled precipitation change without treating an unexplained residual as a circulation observation.

All rows use the same 49 cells, the full preindustrial control, the final 10 warm samples and Gaussian-area weights. Percentages are relative to the area's **increment**, not total precipitation. Only the 12×CO₂ first column is explicitly attributed in the paper; the others apply its released recipe to the remaining fields.

| CO₂ multiplier | Released thermal recipe | Baseline-normalized liquid scaling | Exact symmetric modeled-humidity term |
|---|---:|---:|---:|
| 2× | 43.04% | 135.36% | 96.45% |
| 4× | 48.90% | 155.38% | 103.71% |
| 6× | 52.31% | 166.70% | 107.04% |
| 8× | 55.32% | 176.28% | 109.60% |
| 12× | 61.75% | 197.39% | 114.51% |

At 12×, the complement goes from **+38.25%** in the released calculation to **−97.39%** under baseline-normalized liquid scaling, or **−14.51%** for the exact simulated-humidity split. The latter remains negative at the 2,500 m and 3,250 m cutoffs and when using final 25 or all 100 warm samples. More than 100% means a term is offset, not that the model produces additional precipitation.

**What is and is not identified.** The same archived precipitation and warming support opposite signs in these scalar attributions. This is evidence against interpreting the reported +38% as an independently determined circulation share, **not** evidence that circulation lessens Antarctic precipitation, that this alternative is the true partition, or that the simulated snowfall or ice-sheet resilience is wrong. Near-surface humidity itself can change because of atmospheric transport. A direct test of circulation requires matched vertically resolved humidity and wind, including transient covariance and evaporation, or a controlled model experiment; see the [moisture-budget method of Seager et al.](https://doi.org/10.1175/2010JCLI3655.1). Those fields are not in the six released experiment archives checked. The archive also lacks the precipitation/insolation counterfactual ice-output tables called by the released Figure 6 script; this analysis does not infer unpublished regional counterfactual volumes from that plot.

From the working directory containing the extracted experiment folders, run:

```sh
python /path/to/normalization.py 12CO2
python /path/to/normalization_scalar.py
```

The scalar implementation independently checks the original and normalized formulas and closes the exact symmetric split. [Full results](normalization-results.txt) include the other forcings, masks, and averaging windows. No third-party datasets or scripts are redistributed.

Independent, AI-assisted reproducibility analysis. Not externally peer reviewed.
