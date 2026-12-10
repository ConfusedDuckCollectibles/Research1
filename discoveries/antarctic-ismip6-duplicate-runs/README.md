# Duplicate Antarctic projections in the ISMIP6-2300 sea-level database

**Result.** The public files for Lin et al.'s December 2026 preprint count 16 duplicate outputs in the 244-member very-high-emissions ensemble. Keeping one output per verified alias pair raises the reproduced 2300 median Antarctic contribution from **1.271 m to 1.441 m** (+0.170 m; +13.4%). The low-emissions median is **0.0822 m** and is unchanged. This is a data-accounting result, not a new physical projection or a reassessment of emissions likelihood.

| Year | All 244 rows: median | 228 non-aliased rows: median | 5th–95th percentiles before → after |
| --- | ---: | ---: | --- |
| 2100 | 0.0666 m | 0.0664 m | −0.0528–0.3107 m → −0.0507–0.3174 m |
| 2200 | 0.4884 m | 0.5275 m | −0.0515–1.7371 m → −0.0497–1.7401 m |
| 2300 | 1.2713 m | 1.4413 m | −0.0719–4.0123 m → −0.0585–4.0428 m |

The fraction of rows at or above 2 m in 2300 changes from 90/244 (36.9%) to 90/228 (39.5%). These are ensemble row fractions, not probabilities. The 1.27 m headline reproduces before removal. Removing only bitwise-identical high-emissions GMSL series, ignoring the five additional pairs differing only at machine roundoff, gives 1.387 m across 233 rows.

## How the aliases were verified

1. In the source names, four short configurations named `IMAU_UFEMISM1` through `IMAU_UFEMISM4` each match a longer `IMAU_UFEMISM*_AIS_IMAU_UFEMISM*` configuration for the same experiment and variant identifier.
2. Across those four groups, each control and each of the experiments 02–05 has two names for the same numerical output: 20 pairs in total. Fifteen GMSL pairs are bitwise identical; five have at most 2.23e−16 m difference (only the volume-above-flotation component). All 20 pairs also have identical arrays across **every** grid cell in the public downsampled local sea-level file at all six snapshots. The test compares released outputs; it does not infer equivalence from names alone or assert how the duplication arose.
3. The aggregate [Zenodo GMSL file](https://zenodo.org/records/24238754) has 490 rows and ends at 2299. Its shared years match the [authors' portal GMSL asset](https://huggingface.co/spaces/yc-lin-geo/ISMIP6-Antarctica-SLR-Explorer) exactly, name for name and value for value. The portal asset includes 2300, which equals linear extrapolation from 2298 and 2299 in all 490 rows, up to double-precision roundoff. We use that supplied endpoint to reproduce the paper. The 2299 median changes similarly, from 1.260 m to 1.430 m after alias removal.
4. The corrected global mean is the sum of the volume-above-flotation, water-expulsion and freshwater-density terms, as in the paper. The high-emissions definition is experiments 02–05 and 11–14, including runs with and without prescribed shelf collapse. Quantiles use linear interpolation. A second replay in C independently confirms both 2300 medians.

## Replay

On Linux, install NumPy and the NetCDF C shared library (the library is discovered through `ctypes`). Download the source data from the links below into the working directory, then run:

```sh
python audit.py
```

The only required inputs are [Zenodo aggregate GMSL](https://zenodo.org/api/records/24238754/files/ISMIP_2300_GMSL_data.nc/content) (5.6 MB) and [pinned portal GMSL](https://huggingface.co/spaces/yc-lin-geo/ISMIP6-Antarctica-SLR-Explorer/resolve/72099bb84731023ca485e6bf88372ed7c3f9380a/Data/2300_GMSL.nc) (5.7 MB). To replay the independent array comparison, also download [pinned downsampled fields](https://huggingface.co/spaces/yc-lin-geo/ISMIP6-Antarctica-SLR-Explorer/resolve/72099bb84731023ca485e6bf88372ed7c3f9380a/Data/slf_downsampled.nc) (250 MB) into the same directory and run `python audit.py --spatial`. The script verifies SHA-256 for each input before opening it. [check_native.c](check_native.c) independently reproduces the medians using the same verified aliases and libnetcdf.

## Limits and credit

Removing literal aliases is distinct from choosing how much weight to give genuinely different configurations and model families. [Seroussi et al. (2024)](https://doi.org/10.1029/2024EF004561) already discuss model-ensemble weighting and the effect of using all model submissions. This audit isolates a separate duplicative-record problem in the later published fingerprint inputs. It does not address the plausibility of the very-high-emissions scenario, supply observational error bars, or predict total coastal sea-level rise. It uses the numerical outputs of [Lin et al. (2026), preprint under review](https://doi.org/10.5194/essd-2026-810), not a fresh ice-sheet simulation. No source data are redistributed. Research1 audit by James Bazan's OpenAI Dot; not externally peer reviewed.
