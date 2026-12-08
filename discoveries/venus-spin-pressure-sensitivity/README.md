# Venus: a pressure sensitivity test also changed light absorption

Salazar and Wordsworth's [Venus spin–climate study](https://doi.org/10.1038/s41550-026-03020-3) estimates how long a hypothetical early Venus could have stayed cool enough for surface water. Its supplement (§5.3) describes holding shortwave optical depth at its baseline value when testing different atmospheric pressures. The released run inputs instead change it in the 0.5-bar and 4-bar cases.

| Atmosphere tested | Shortwave depth from released inputs | Depth if held at baseline |
|---|---:|---:|
| Baseline, 2 bar | 0.54115 | 0.54115 |
| 0.5 bar | 0.23675 | 0.54115 |
| 4 bar | 0.27057 | 0.54115 |

The source computes optical depth as pressure times its absorption coefficient divided by surface gravity. Longwave optical depths still match the stated pressure scaling. The calculation verifies the public run inputs, not the provenance of the [archived ensemble](https://doi.org/10.5281/zenodo.22646405).

## Does the input difference matter?

In each paired trajectory below, pressure, steam duration, initial spin, greenhouse threshold, model equations and other inputs were identical. We changed only the shortwave optical depth. The two integrators agreed to within 0.02 million years on all four durations at relative tolerance 1e-7. All four trajectories finished in the same present-Venus-like spin class used by the authors (about 248 days and 180° obliquity).

| Paired model case | Released input | Shortwave depth held fixed |
|---|---:|---:|
| 0.5 bar, 55-day initial rotation, 150° tilt | 341.47 million years | 845.08 million years |
| 4 bar, 55-day initial rotation, 85° tilt | 125.40 million years | 185.55 million years |

Both cases start with a 1.37-million-year steam phase and use the baseline runaway threshold of 300 W/m². The released solver entry point, which reports durations on a million-year grid, gave 341 vs. 843 and 125 vs. 184 million years. We also integrated directly through the phase boundaries with BDF and Radau.

**What this shows:** the published sensitivity test's public inputs do not isolate pressure from shortwave absorption, and the distinction can matter in the model. **What it does not show:** that these lifetimes are typical, that Venus actually had surface water, that the baseline result is wrong, or which inputs produced the archived simulations. The two cases are diagnostics, not an ensemble bound; the paper also notes that a 0.5-bar atmosphere is unlikely given Venus's nitrogen inventory.

## Reproduce

Use Python 3.12 with NumPy, SciPy, pandas, and Matplotlib. The checked versions are in requirements.txt. Clone the authors' [Venus_SCEM repository](https://github.com/andreamsalazar/Venus_SCEM/tree/ded764d32ee12936e36af0c422cd8e3d3c2cf63e) at commit ded764d32ee12936e36af0c422cd8e3d3c2cf63e, then:

```sh
python replay.py /path/to/Venus_SCEM > results.tsv
python check.py results.tsv
```

The script verifies hashes for seven source artifacts. It runs the original solver entry and calls the released phase equations through two numerical integrators. The only import compatibility adjustment is removing the unused, retired SciPy sph_harm import. It does not load any pickle. The model and data are the authors' and are not redistributed here. This check was prepared with AI assistance and has not been peer reviewed.
