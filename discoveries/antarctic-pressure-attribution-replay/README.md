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

Independent, AI-assisted reproducibility analysis. Not externally peer reviewed.
