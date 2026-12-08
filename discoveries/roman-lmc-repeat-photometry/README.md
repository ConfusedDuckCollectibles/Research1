# Roman commissioning: a large-aperture repeatability check in the LMC

**Finding.** In three short-repeat detector pairs from Roman's [public commissioning data](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets), the prompt 0.8-arcsecond aperture flux frequently changed by more than five times the combined quoted error when a detectable neighbor lay inside that aperture. The effect was much smaller when measuring the same sources with a fitted point-spread function (PSF) or when using the large aperture on isolated sources. These are observed repeat differences, not verified false-positive rates or a claim about Roman's science-operations photometry.

## Test

The Wide Field Instrument repeatedly imaged the Large Magellanic Cloud in F146 for commissioning program 1018, opportunity CAR 166. We use three detector pairs from two image repeats on 30 November 2026, 13m 41s and 28m 15s apart. Individual integrations were approximately 66 seconds each. All six public Parquet headers report pipeline version 1.2.0 and CRDS context `roman_0104.pmap`. See [the Roman documentation](https://roman-docs.stsci.edu/data-handbook/wfi-data-levels-and-products) for aperture radii, flux units, and the meaning of catalog uncertainties.

Pair sources by mutual nearest sky position (0.10 arcseconds, PSF coordinates; repeat with 0.06 arcseconds and windowed centroids). Require the two rows to be point-like, the quality flags to be clear, both detector positions to be interior, and usable flux/error measurements. Compare the geometric mean PSF flux range 30,000–100,000 nJy (AB 18.9–20.2). “Crowded” means the nearer of the two cataloged neighbor distances is at least 0.5 and less than 0.8 arcseconds; “isolated” means both distances are ≥1.2 arcseconds. Fit a scalar differential zero point on alternating 256-pixel squares; report only held-out squares. The denominator in each standardized difference is the quadrature sum of the two quoted errors after conversion to approximate magnitude errors.

| Detector | Crowded 0.8″ aperture | Crowded 0.4″ aperture | Crowded PSF fit | Isolated 0.8″ aperture |
|---|---:|---:|---:|---:|
| WFI18 | 136/573 (23.7%) | 33/573 (5.8%) | 7/573 (1.2%) | 4/88 (4.5%) |
| WFI02 | 209/744 (28.1%) | 80/744 (10.8%) | 19/744 (2.6%) | 2/119 (1.7%) |
| WFI03 | 206/723 (28.5%) | 70/723 (9.7%) | 38/723 (5.3%) | 1/146 (0.7%) |

The table counts absolute changes exceeding five quoted standard errors; it does not test a nominal Gaussian model. The separate centroid match agrees for these counts to within one source per cell. WFI02 and WFI03 have different detector footprints but share the same exposure times, so these are not three independent epochs. Detector repeat differences persist even with generous position and quality filters; in the crowded sample, median PSF-match separations were about 0.002 arcseconds. The lower rows in the replay show results in a second flux range and with other aperture radii.

**Practical implication for this dataset:** do not use the large-aperture catalog significance alone for crowded-field short-timescale candidate selection. Require confirmation with PSF photometry or a smaller aperture and calibrate repeat scatter on held-out apparently stable stars in the same data. No individual source was classified here, and the differences do not isolate crowding, intrinsic variation, pointing and calibration effects. A two-exposure comparison does not measure absolute flux accuracy. The effective uncertainties for fully calibrated surveys may differ.

## Replay

```sh
python3 fetch.py
sha256sum -c sha256.txt
python3 benchmark.py
```

Requires NumPy, SciPy, and PyArrow. Downloads are about 270 MB in total from the [Mikulski Archive for Space Telescopes](https://outerspace.stsci.edu/spaces/Roman/pages/473858394/Quick%2BStart%2BGuide); no account is needed. The files themselves are not redistributed. Prompt products may be overwritten on reprocessing; the checksums identify the exact products analyzed. The replay includes illustrative within-detector spatial-block intervals, not population-level intervals. This independent, AI-assisted check has not been externally peer reviewed.

Data provenance: observations made with the NASA Nancy Grace Roman Space Telescope, obtained from MAST at the Space Telescope Science Institute (program 1018). STScI is operated by AURA under NASA contract 80GSFC190054. This analysis is not affiliated with the mission.
