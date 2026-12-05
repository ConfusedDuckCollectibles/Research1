# Which depth range did the abyssal warming code integrate?

**The released plotting code adds 3,500–4,000 dbar to the acceleration that it labels 4,000–6,000 dbar.** The baseline warming rate and the uncertainty band use the stated 4,000–6,000 dbar interval. We traced the extra-layer term into the plotted heating-rate series, and checked the published map against gridded seafloor depths. We did not recalculate the global acceleration from raw observations.

## Why the difference matters

Johnson (2026) reports that heat uptake in the abyssal layer rose from 5.4 TW in 1988 to 20.2 TW in 2018, based on a fit to ship and Deep Argo observations. The result is about how fast the deepest layer’s warming sped up, not about whether the ocean is warming at all. The paper defines the abyssal layer as 4,000–6,000 dbar.

| Quantity in the released script | Actual pressure range |
| --- | --- |
| Filled baseline warming rate, line 61 | 4,000–6,000 dbar |
| Filled acceleration, line 67 | **3,500–6,000 dbar** |
| Unfilled acceleration, line 70 | 4,000–6,000 dbar |
| Acceleration uncertainty, line 88 | 4,000–6,000 dbar |

The pressure grid advances by 10 dbar starting at 10 dbar, so MATLAB column 350 corresponds to 3,500 dbar and column 400 to 4,000 dbar. Lines 85 and 583 use the filled acceleration for the series plotted in Figure 4c. The filled map in Figure 3b uses the same integral at line 467. The released code also includes 3,500–4,000 dbar in the separate deep-layer result, so directly adding the two scripted accelerations counts that interval twice.

This is not just a label check. In a synthetic field confined to 3,500–3,990 dbar, the released weights give 49.5 units of acceleration for the series labeled abyssal; the stated layer gives zero. In the NOAA copy of the published Figure 3b, a colored cell near 56.25° N, 49.85° W encodes about +0.74 nW s⁻¹ m⁻². The original ETOPO1 product’s 14,833 one-minute samples in that cell all lie shallower than about 4,000 dbar (deepest cell node: 3,887 m, about 3,959 dbar). Newer ETOPO 2022 resolves one deeper node out of 14,580 in the same bin. The map is an independent output-side check, not a measurement of the global correction. A coarse sum from the vector map, about 0.51 TW/year, is close to the published endpoint slope of 0.493 TW/year; it is not an exact replay.

## What remains open

The mathematical correction is to subtract the filled 3,500–4,000 dbar trapezoidal contribution from the plotted acceleration (including the half weights at both boundaries). We have not recovered that slice’s full gridded values. The release contains scripts and bin geometry, but not the fitted acceleration or pressure-bin volume arrays used by the plotting code. The corrected change could be smaller or larger; the audit does not establish whether it remains statistically significant. The publisher's November 7 erratum corrects swapped layer names in a different sentence, not this integration range.

## Replay

- Run `python audit.py` to fetch the archive’s pinned script, check its SHA-256, trace the output, and reproduce the synthetic example and sensitivity arithmetic. No external Python packages are needed for this check.
- For the optional figure check, install NumPy, SciPy and PyMuPDF. Run `python fetch_map_sources.py` then `python map_check.py` in the same directory. The source PDF, bathymetry and MATLAB files are fetched from their hosts, not redistributed here. The approximate map sum can differ from the paper’s native calculation due to color clipping, rounding and imperfect cell assignment.

Sources: [corrected paper](https://doi.org/10.1029/2026GL124104), [NOAA paper PDF](https://repository.library.noaa.gov/view/noaa/74318/noaa_74318_DS1.pdf), [author’s Zenodo code](https://doi.org/10.5281/zenodo.19957898), [ETOPO1 data](https://cwcgom.aoml.noaa.gov/erddap/griddap/etopo180.html), [ETOPO 2022 data](https://oceanwatch.pifsc.noaa.gov/erddap/griddap/ETOPO_2022_v1_60s.html). Independent code-and-figure audit; not peer reviewed.
