# Roman M13: a 10% estimator mismatch between two commissioning epochs

Stars in Roman's early M13 exposures generally looked about **14% fainter** in November than in October when measured with the prompt catalog's fitted star-image model (PSF). The same stars looked about **4% fainter** with the catalog's 0.4-arcsecond aperture. The median relative difference between methods was **9.7%**. This is a calibration comparison, not an observed dimming of M13 or an assessment of Roman's science-mode calibration.

## What was compared

[STScI's M13 commissioning dataset](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/high-cadence-time-series-datasets#dataset-l-m13-time-series), program 1055: five October 2 exposures on WFI02 and 36 November 4–5 exposures on WFI14, all F146. This is the subset in the exact supplied manifest, not a random sample or the full program. We require reciprocal sky matches within 0.15 arcsec, no catalog neighbor within 1.5 arcsec in either exposure, positive fluxes, PSF signal-to-error above 30 in both exposures, no image-flag bits 1 or 2, and no PSF fit flags. Sources are catalog detections, not independently classified or established nonvariables.

For each of the 180 cross-epoch exposure pairs, compute the median November/October ratio among the matched sources (median 419 matches per pair). Then summarize those medians. Neither matched sources nor exposure pairs are independent and the quantiles below are descriptive, not confidence intervals.

| Measurement | Median November / October | 5th to 95th percentiles across pairs |
| --- | ---: | ---: |
| Catalog PSF flux | 0.8642 | 0.8551–0.8782 |
| Catalog 0.4″ aperture flux | 0.9562 | 0.9513–0.9614 |
| Catalog 0.8″ aperture flux | 0.9681 | 0.9564–0.9765 |
| PSF/aperture flux ratio, 0.4″ | 0.9034 | 0.8915–0.9171 |
| Catalog image width | 1.0848 | 1.0737–1.1066 |

The PSF/aperture ratio shifts in the same direction in all four sky quadrants. A tighter 0.10″ match with PSF signal-to-error above 50 and the alternate 1″ isolation cut gives 0.8998. Within-epoch comparisons are much closer to unity: 0.997–1.006 in October and 0.990–1.008 in November for the 5th–95th percentile medians of PSF/0.4″.

## Independent flux measurement from pixels

Read the WCS, data, and pixel quality flags in one calibrated Level 2 exposure per epoch. At the independently matched catalog positions, refine the centroids locally, reject bad or saturated pixels in the aperture, and subtract a local annular background. The 117 stars that pass this independent extraction have median November/October ratios of 0.959, 0.983, 0.978, and 0.967 for circular radii 3.5, 5, 7, and 8.5 pixels. The header pixel-area correction changes these ratios by less than 0.1%. The catalog PSF ratio on the **same** selected stars is 0.858. This checks the discrepancy with a separate flux estimator, not a separate set of telescope observations.

## Limits and use

STScI [already describes changing focus and pointing during commissioning](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/high-cadence-time-series-datasets) and [documents that jitter convolution was disabled for the catalog PSF templates](https://roman-docs.stsci.edu/roman-news-hub/known-issues/known-issues-for-wfi-exposure-level-data-products). The new information here is the **measured size and repeatability of the effect in this M13 subset**, not discovery of that known limitation. Epoch, detector, pointing, calibration, and thermal history change together, so this does not isolate their individual contributions or establish a correct absolute zeropoint. In these products, do not interpret a raw two-epoch fitted-flux change near 10% without checking the estimator and locally matched comparison sources. This is not a catalog of new variables, and it does not extend to other Roman data releases.

## Replay

Requires Python 3.11 or newer, numpy, scipy, pyarrow, and (for the pixel test) roman_datamodels with its ASDF dependencies. Use a clean directory and obtain data from MAST; no source-image or catalog bytes are redistributed here. The scripts used Roman Data Models 1.2.0 and PyArrow 26.0.1. The fetcher reads only selected Parquet byte ranges, around 230 MB total, from the public archive. If a request fails temporarily, rerun the same command; completed column extracts are reused.

```sh
python small.py $(cat catalog-manifest.txt)
python fullverify.py
```

For the optional pixel check, download these two files (roughly 200 MB each), then run `python pixelcompare.py`:

```sh
base=https://mast.stsci.edu/search/roman_wfi/api/v0.1/retrieve_product
curl -fL "$base?product_name=r0105501001001004001_0001_wfi02_f146_cal.asdf" -o oct_wfi02.asdf
curl -fL "$base?product_name=r0105502001001008001_0001_wfi14_f146_cal.asdf" -o nov_wfi14.asdf
sha256sum -c image-sha256.txt
```

The measurements use the December 8 commissioning release. If MAST updates the files, record the new hashes and rerun rather than assuming results transfer. This analysis was developed with AI assistance and has not been externally peer reviewed.
