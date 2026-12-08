# A Venus habitability sensitivity test depends on how opacity is held fixed

[Salazar and Wordsworth (2026)](https://doi.org/10.1038/s41550-026-03020-3) model how atmospheric tides could spin Venus out of an early temperate state. Their baseline maximum, about 0.29 billion years for trajectories ending in the modern spin class, is not challenged here. We found that one documented sensitivity test and its released parameter file attenuate incoming sunlight differently. Applying the sensitivity test **as described in the supplement** gives an early temperate interval slightly over **one billion years** in the model, even at the baseline runaway-greenhouse threshold.

This is a counterexample to a blanket less-than-one-billion-year interpretation of the model's described sensitivity envelope. It is **not** evidence that Venus had a long-lived ocean or that it was habitable recently. The authors consider a thin, 0.5-bar early atmosphere unlikely, given their interpretation of Venus's nitrogen inventory.

## What differs

Supplementary §5.3 says shortwave optical depth stays fixed when the habitable-state surface pressure is reduced from 2 to 0.5 bar. With the baseline inputs, its dimensionless value is 0.541. The released [0.5-bar parameter file](https://github.com/andreamsalazar/Venus_SCEM/blob/ded764d32ee12936e36af0c422cd8e3d3c2cf63e/sensitivity_tests/ps_0.5bar/venus_run_input) gives a shortwave coefficient of 0.42×10⁻⁴. The [model](https://github.com/andreamsalazar/Venus_SCEM/blob/ded764d32ee12936e36af0c422cd8e3d3c2cf63e/model/run_Venus_evolution.py#L590-L607) multiplies the coefficient by pressure divided by gravity, so that input gives **0.237**, not 0.541. In both variants we let the longwave depth decrease with pressure.

## Matched trajectory

We start at 80 days of rotation, 145° of obliquity and a steam phase lasting 1 million years. Those values fall within the published search ranges. We vary only the stated atmospheric parameters and, separately, the greenhouse threshold. The point was found by searching initial conditions; these results cannot estimate the frequency of long-lived states.

Using a small step cap and stricter tolerances, two different numerical solvers agree on the following outputs. A negative period denotes retrograde spin.

| Atmosphere and threshold | Continuous temperate interval | Final signed rotation |
|---|---:|---:|
| 2 bar, 300 W/m², baseline opacity | 0.194 Gyr | −247.711 days |
| 0.5 bar, 300 W/m², released input | 0.387 Gyr | −247.711 days |
| 0.5 bar, 300 W/m², fixed shortwave optical depth | 1.042 Gyr | −247.711 days |
| 0.5 bar, 320 W/m², fixed shortwave optical depth | 1.517 Gyr | −247.710 days |

The 320 W/m² case is an upper-end sensitivity test, not necessary for the result; the authors regard it as higher than recent estimates. The 300 W/m², fixed-opacity trajectory begins about 2 million years after model time zero. It meets the source model's final-period tolerance for the modern class, and has retrograde spin. It does not exactly match Venus's present period. All three integration profiles give a retrograde endpoint for the cases shown; the opacity choice, not a change of solver, moves the 300 W/m² case across one billion years. This observation concerns one trajectory, not the entire ensemble.

## Reproduce

Use `replay.py` with a locally downloaded and reviewed copy of the pinned [upstream source and bundled model inputs](https://github.com/andreamsalazar/Venus_SCEM/tree/ded764d32ee12936e36af0c422cd8e3d3c2cf63e/model), preserving the adjacent `input_data/` directory. The harness runs the upstream model definitions with deterministic inputs and stops before its Monte Carlo generation. It uses Python 3.12 with SciPy 1.17.0, NumPy 2.3.5, pandas and Matplotlib:

```sh
MPLBACKEND=Agg python replay.py /path/to/model/run_Venus_evolution.py
```

The solver runs and default-profile contrast are in [output.csv](output.csv). We did not rerun the full 50,000-model baseline or re-tabulate the [authors' archived ensembles](https://doi.org/10.5281/zenodo.22646405). The new result is an AI-assisted, independently reproducible sensitivity check, not externally peer reviewed.
