# An Antarctic meltwater figure does not replay from the two released raster levels

This is a reproducibility check, not a new estimate of Antarctic melting or ice loss. We integrated all 460 pairs of public 1 km Antarctic lake-fraction maps from Wei et al.'s [Zenodo v3 archive](https://doi.org/10.5281/zenodo.24109787), covering 23 melt seasons with 20 labeled composites each. Neither released level reproduces the continental seasonal curve in [Figure 10](https://essd.copernicus.org/articles/18/9315/2026/#fig10) by direct area integration. The missing link matters because the curves are used to interpret the timing and size of surface ponding. An undocumented mask, source revision, or figure-specific operation could explain the difference.

## Checks

Each positive finite lake fraction at or below 1 contributes that fraction times the EPSG:3031 grid cell's projected area, 1 km². Each season contributes equally within an observation bin. We did not extrapolate into missing cells. Figure values were digitized approximately from the original journal image, using the gray markers and separately the upper edge of the colored regional stack.

| Composite bin | Figure 10 continental (approx.) | Public Level 0 | Public Level 1 |
|---|---:|---:|---:|
| 7 | 420 | 295.4 | 167.4 |
| 10 | 1059 | 949.3 | 637.3 |
| 11 (Jan 17) | 1092 | 1092.5 | 734.0 |
| 12 (Jan 25) | 939 | 1068.4 | 742.8 |
| 14 (Feb 10) | 438 | 1005.7 | 612.4 |

Units: projected km² for the raster integrations; km² as labeled in the paper for the digitized values. The two figure readouts agree to within 11 km² across bins 7–14. Slight pixel-digitization error cannot account for these differences. With a separate ellipsoidal area correction from the local projection scale, Level 1 still gives 731.3, 740.4 and 608.6 km² at bins 11, 12 and 14, respectively. Bin 11 is the pooled peak in the chart and raw release, but the filtered release peaks at bin 12 by less than 9 km². This is not evidence that the physical peak moved. Section 4.4 separately reports 1286 km² as the mean of annual peaks. Taking the peak separately within every complete season gives 1503.1 km² from Level 0 and 993.0 km² from Level 1; this is a different operation from taking the peak of the mean curve. Release-level filtering changes which composite attains the maximum in five of the 23 seasons. The 4103 km² figure in Section 4.3 uses pixel-wise annual maxima and is not the simultaneous area or tested here.

## Training code does not establish archive provenance

The sample-construction template in the same release computes a boolean test for MODIS QA bit 10, then bitwise-ANDs the original QA word with that boolean. Given Earth Engine's [integer bitwise semantics](https://developers.google.com/earth-engine/apidocs/ee-image-bitwiseand), this passes every word with bit 10 set and, if bit 10 is clear, additionally tests bit 0. The MOD09GA [band documentation](https://developers.google.com/earth-engine/datasets/catalog/MODIS_061_MOD09GA) specifies bit 10 as the internal cloud flag, not bit 0. This deterministic logic result is not a measured error rate: the bit combinations are not equally frequent. The public code also uses NDWI callback names that do not match its own declarations; the distributed files are templates. The code actually run to produce the archived rasters is not established by either check.

## Replay

Obtain Data.zip and Code.zip from the pinned DOI and [Figure 10](https://essd.copernicus.org/articles/18/9315/2026/essd-18-9315-2026-f10-high-res.png) from the journal. Do not substitute other versions.

- Data.zip SHA-256: `22b16fe7defbb3b8a8fc6d70c79fe16564a29968fe62262c131a605bb180e2ff`.
- Code.zip SHA-256: `10021fc8298f927c5913f9785a3af9d5450a5656f0f2ddfa7a48bf3cf66bbdb7`.
- Figure PNG SHA-256: `5c0bc782f53ecbd306438b6816b3aad3da007ab55e8e22a476e928c74d3df8be`.

Run with Python 3, NumPy, GDAL Python bindings and Pillow; the optional area-weighting uses pyproj and the independent reader uses a C++17 compiler and libtiff (Linux libtiff.so.6 in the test environment).

```sh
python3 area.py
python3 summarize.py
python3 weighted.py
python3 figure.py f10.png
python3 qa.py
g++ -O3 -std=c++17 -fno-strict-aliasing mirror.cpp -l:libtiff.so.6 -o mirror
python3 independent.py
```

Source: [Wei et al., Earth System Science Data (2026)](https://doi.org/10.5194/essd-18-9315-2026), especially Sections 3.7, 4.4 and 5. Independent audit, not peer reviewed. It tests the relationship between published figures, dataset release and template; it makes no claim about the sign of a long-term trend, individual lake detections, or projected sea level.
