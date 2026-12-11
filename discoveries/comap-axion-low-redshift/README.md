# COMAP axion forecasts: lower-redshift galaxies cannot sharpen the current best mass window

**COMAP's 26–34 GHz band places a hard limit on which axion masses a nearby catalogue can test.** Galaxies at redshifts below 0.5 or 1.6 reach at most **0.422 or 0.731 meV**, respectively. Neither sample reaches the present best window of **0.8–0.9 meV**. A new sensitivity at a different mass is not an improvement to that window.

There is a separate sensitivity issue. In a comparison based on the public catalogues, the number of available lower-redshift galaxies and reduced dimming, after accounting for the different particle mass, did **not** produce the proposed more-than-fourfold gain in the coupling bound, even before imposing actual sky or frequency masks. In a simple equal-noise, equal-column forecast using independent sources, the best new-mass sensitivity was **0.84–0.86 times** the high-redshift benchmark, not four times better. For a real improvement, map-level noise, the filtered dark-matter column, and the aperture have to do the work. This is not a reanalysis of the measured radio maps.

## What was tested

[Dunne et al., §VI](https://arxiv.org/html/2612.17302v1#S6) propose adding nearby DESI and HETDEX galaxies to the existing COMAP stacks. They recognize that the target mass changes in the same frequency band and that the dark-matter column needs to be recalibrated. We isolate the effect of going to lower redshift and ask what the actual tracer counts can do *before* making those additional calibrations. Their null result and measured upper limit at higher redshift are untouched.

1. **Frequency coverage.** One decay photon has rest frequency `nu_rest = m c²/(2h)` and arrives at `nu_obs = nu_rest/(1+z)`. At the top of COMAP's band, HETDEX [O II] with `z ≤ 0.5` reaches `nu_rest ≤ 51.0 GHz` (0.421838 meV) and the illustrative lower-redshift DESI BGS/LRG/ELG range `z ≤ 1.6` reaches `≤ 88.4 GHz` (0.731186 meV). At 96.8 and 108.8 GHz rest, the low-redshift edges are instead 1.8471 and 2.2. These are nominal band edges, not guaranteed usable channels.
2. **Dimming versus mass.** Eqs. (1)–(3) give a response per unit `g²` proportional to `nu_rest³ * [1 + 2 n_CMB]/(1+z)²` at fixed comoving dark-matter column, angular aperture and observed bandwidth. The emitted energy per mass is constant and the decay rate scales as the mass cubed. At fixed observed frequency, the blackbody factor depends on `nu_obs/T_CMB,0`, not on redshift. The remaining response therefore scales as `(1+z)`, not as `(1+z)^(-2)`: the mass-cubed effect more than cancels the gain from reduced dimming. We also verify this using luminosity distance `D_L=(1+z)D_M` and aperture mass `M=Sigma_com * Omega * D_M²`. For example, at equal observed frequency, moving from z=2.6 to z=0.3 weakens the single-source coupling sensitivity by a factor `sqrt(3.6/1.3) ≈ 1.66`. Assuming otherwise identical independent noise, approximately 1,963 times as many sources would be needed for a fourfold improvement in the coupling limit at the **different** mass.
3. **Catalogue forecast.** In the three fields of Table 1, we applied nested rectangular boxes of 1°, 1.5°, and 2° half-width (RA differences multiplied by the cosine of the center declination). We used public HETDEX PDR1 source types `lae` at z=2.4–3.4 and `oii` at z=0–0.5, and unique DESI DR1 Main Bright/Dark spectra (`ZCAT_PRIMARY`, `ZWARN=0`, `SPECTYPE=GALAXY`) at z=0–1.6. For each rest frequency we keep a source only when its predicted center lies at 26–34 GHz. The high-redshift benchmark at 102.8 GHz (0.8503 meV) uses just the HETDEX catalogue, deliberately not the extra high-z QSO information. The best low-redshift benchmark scans 26–88.4 GHz in 0.1 GHz steps; that catalogue combines HETDEX [O II] and DESI. At unit column and independent equal noise, the inverse variance on amplitude `g²` is proportional to the sum of squared responses. The resulting gain in the limit on `|g|` is the fourth root of the ratio of those sums.

| Box half-width | Higher-z tracers at 102.8 GHz | Lower-z entries at best rest frequency, 39.4 GHz | Low-z coupling sensitivity relative to high-z | Extra low-z column needed for 4×, all else fixed |
|---:|---:|---:|---:|---:|
| 1.0° | 3,576 | 11,304 | 0.8585× | 21.71× |
| 1.5° | 8,914 | 26,651 | 0.8460× | 22.35× |
| 2.0° | 15,561 | 46,060 | 0.8443× | 22.45× |

The best rest frequency in this simple forecast is about 0.326 meV. A gain below one means a weaker coupling limit, not an excluded model. The factors in the final column are the **effective signal per galaxy relative to its noise** required in this calculation, not measurements or upper bounds on dark-matter columns. Some boxes are much larger than the actual footprint. Counting all selected sources, treating shared map voxels as independent and not deduplicating HETDEX against DESI are deliberate simplifications. The actual mask, beam, redshift offsets and selection completeness, correlated foreground and instrumental noise, and the filtered column can change the practical result. The table does not bound an optimized low-redshift observation; the frequency coverage does.

## Replay

Python 3 with NumPy, `curl` and the public catalogue endpoints are needed. This downloads a 225 MB HETDEX FITS file. No raw survey rows or COMAP maps are redistributed.

```sh
curl -fL https://web.corral.tacc.utexas.edu/hetdex/HETDEX/pdr/pdr1/hetdex_source_catalog_2/hetdex_sc2_v1.5.fits -o hetdex.fits
sha256sum hetdex.fits
sh desi-query.sh
python3 analytic.py
python3 census.py hetdex.fits
sh direct.sh
python3 crosscheck-desi.py
```

HETDEX SHA-256: `5183b41eb5adfe924cd4330b9d7497e673c99544c112929abbf390c8380d3958`. The census checks the column schema, catalogue length, unique HETDEX IDs, and matching bin counts from a FITS header-driven NumPy parser and a separate row-wise binary decoder. Its radio response is checked against the luminosity-distance computation; the power-of-weights sums also have an independent scalar replay. A separate server-side DESI query agrees with the downloaded-table count for each field at 39.4 GHz in the 1° boxes. The saved expected output records the computed counts, not instrument-measured limits.

**Sources:** [Dunne et al., Dec 2026, §§II–VI](https://arxiv.org/abs/2612.17302); [Mentuch Cooper et al., HETDEX PDR1](https://arxiv.org/abs/2606.04208); [DESI Collaboration, DR1](https://arxiv.org/abs/2503.14745), accessed via [NOIRLab Astro Data Lab](https://datalab.noirlab.edu/data/desi); [Bernal, Caputo & Kamionkowski, decay intensity and CMB stimulation](https://arxiv.org/abs/2012.00771); [Battye et al., luminosity-distance flux and linewidth dependence](https://arxiv.org/abs/1910.11907). See [DESI attribution](DESI-ACKNOWLEDGMENTS.md).

Prepared with AI assistance as an independent analysis. Not externally peer reviewed.
