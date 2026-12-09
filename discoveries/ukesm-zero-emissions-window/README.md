# Where the modeled temperature trend comes from after CO₂ emissions stop

**Finding.** In the public UKESM1.2 realization `r1i1p1f1`, the area south of 45°S (14.64% of Earth) contributes +0.112 °C per century to the global mean trend over the first 250 years of the +5 °C experiment. That's 52.2% of the net global trend. But the same run's first 50 years look nearly flat globally (+0.058 °C/century): the positive contribution from south of 45°S (+0.1695) is almost canceled by the area north of 45°N alone (−0.1328). In the +4 °C run the first 50-year global trend is +0.650 °C/century even though the two runs have similar 250-year trends. The long-window similarity is not telling us that the early adjustment was similar.

[Source paper: Rivosecchi et al. (2026)](https://doi.org/10.5194/esd-17-1889-2026), sections 2.1 and 3.1, attributes much of the persistent modeled warming to the Southern Ocean. This check measures the share and window dependence in one released member per scenario. It does not split ocean from land within the latitude bands or attribute the modeled changes to a physical cause.

| Warming level when CO₂ emissions stop | First 50 years, global | Years 51–150, global | Years 151–250, global | First 250 years, global | Contribution from south of 45°S, first 250 years |
|---:|---:|---:|---:|---:|---:|
| +2 °C | −0.110 | +0.056 | +0.050 | −0.019 | +0.028 |
| +3 °C | +0.015 | +0.250 | −0.068 | +0.200 | +0.078 |
| +4 °C | +0.650 | +0.279 | +0.135 | +0.229 | +0.110 |
| +5 °C | +0.058 | +0.254 | +0.182 | +0.214 | +0.112 |

Values are °C per century, even for shorter windows. These are descriptive linear slopes, not claims of statistical significance. The +2 °C member has a negative full-window global fit despite positive slopes in both later blocks; without the southernmost band's contribution the full-window trend would be −0.047 °C/century **in the additive budget**, not in a counterfactual model with the region removed. The +3 °C member reverses sign in the last century while retaining a positive whole-period trend.

## Method

- Use monthly near-surface air temperature (`Amon/tas`) from the [public UKESM TerraFIRMA archive](https://gws-access.jasmin.ac.uk/public/ukesm/TerraFIRMA/), pinned input versions in `all.urls` and SHA-256 checksums in `sources.sha256`. Calculate model-year means for the first 250 years of each file sequence; each month has 30 days in these outputs. Run years are model dates, not future Gregorian dates or predictions.
- Average across equal-width longitudes. Weight each latitude band by its exact overlap with each native grid-cell row, using half the sine-latitude difference. For each time window, fit annual means by ordinary least squares. Verify all slopes independently with the pairwise-difference identity, and check that the sum of band contributions recovers the global series and slopes.
- This is one realization of one model under CO₂-only forcing, with other forcings and occupied cropland/pasture held at preindustrial conditions. It neither refits the paper's full ensemble nor tests its daily heat extremes or vegetation mechanism. There is no claim that actual Earth temperatures will follow these trajectories.

## Replay

With `curl`, `sha256sum`, Python 3, NumPy and the netCDF C library installed (e.g. `libnetcdf`), run from this directory. The archive downloads total about 790 MiB; no login is needed.

```sh
mkdir -p input
(cd input && xargs -P 4 -I '{}' curl -fLsS -O '{}' < ../all.urls &&
 sha256sum -c ../sources.sha256)
OPENBLAS_NUM_THREADS=1 python replay.py input > replayed.txt
diff -u results.txt replayed.txt
```

The replay also writes `annual.csv`, with the global and four regional annual series. `results.txt` contains band-average slopes (not weighted contributions), plus the temperature difference between last and first 30-year means as a separate diagnostic.
