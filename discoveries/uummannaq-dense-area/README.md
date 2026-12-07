# Uummannaq: the Atlantic Water interface deepens, but dense water remains

Huang et al. [report](https://www.nature.com/articles/s41561-026-02147-2) that a recirculation of meltwater in a West Greenland trough restricts the warm Atlantic Water inflow. We checked what the original temperature and salinity casts establish **without** the circulation reconstruction.

**Across the deep casts, the upper boundary of dense Atlantic Water was about 79 m deeper at the inner line.** Nevertheless, our estimate of the dense cross-sectional area fell only from **9.515 to 8.984 km²** when we matched the two lines by latitude (6% lower). Summing the two original transects without that match instead gives 18.359 and 8.984 km² (51% lower), but the ship sampled very different widths. The casts verify the vertical change. They do not, by themselves, show how strongly deep flow or heat transport was curtailed.

## Estimates from the September 2021 Healy survey

We use the density-anomaly threshold of 27.25 kg/m³ given in Fig. 2 of the [public manuscript](https://www.researchsquare.com/article/rs-7321564/v1). The first column of statistics uses stations 91–105 (U2) and the second uses 106–117 (U1) from the [cruise archive](https://doi.org/10.18739/A2DB7VR5M).

| Measure | Outer U2 | Inner U1 |
|---|---:|---:|
| Sampled width, along line (km) | 140.50 | 53.76 |
| Whole sampled section, approximate area (km²) | 43.27 | 21.74 |
| Dense area on whole sampled line (km²) | 18.359 | 8.984 |
| Dense fraction on whole sampled line | 42.42% | 41.32% |
| Dense area over common latitude span (km²) | 9.515 | 8.984 |
| Dense fraction over common latitude span | 45.75% | 41.32% |
| Median first dense sample at casts reaching 400 m (m) | 184.0 (5 casts) | 262.6 (6 casts) |
| Mean dense thickness within the 200–400 m band at those casts (m) | 200.0 | 137.7 |

The overlapping latitude span is 70.8372–71.3107° N. This is a geometry sensitivity test, not a match of water parcels or channel edges. At density thresholds from 27.15 through 27.35, the matched inner/outer dense-area ratio ranges from 0.93 to 1.01. Using sample-centered layers instead of interpolating crossings gives 18.355 and 8.979 km² for the full lines at 27.25. Those two numerical methods agree much more closely than the different spatial comparisons.

## Scope and replay

The script keeps the downcasts through deepest pressure, drops invalid sentinel rows and uses TEOS-10 for potential density. It integrates the thickness of all observed intervals above the density threshold, then uses trapezoids between casts in along-line distance. Section area uses depth to the deepest sampled bin, not gridded bathymetry. It does not extrapolate beyond end stations or to the bottom. The simple density cutoff follows the cited paper's diagnostic and does not identify the origin of every individual sample.

No result here estimates currents, net Atlantic Water influx, or heat delivery. The study also used de-tided shipboard velocities and ocean models. Separating geometry from circulation is the point of the check: **a substantial amount of dense water can still be present while its net transport is small.** The cast result is not a counterexample to the reported flow reversal and does not extend to other seasons.

From this directory, with Python 3.12:

```sh
python -m pip install numpy==2.3.5 gsw==3.6.23
python fetch.py
python hydro.py
```

The 27 public input objects are identified and hashed in `casts.tsv`; no cruise files are copied into this repository.
