# The western Congo swamp fire trend depends on which satellite record is used

Three public burned-area products agree that the Western Congolian swamp forests burned less in March 2025–February 2026 than in the preceding fire season. They do **not** agree on how fast the area burned has changed over the past thirteen fire seasons. On the same annual windows and ecoregion boundary, ESA's merged MRBA60 product gives a **6.87% annual increase**, versus **1.68% in MODIS** and **1.71% in VIIRS**. Leave-one-season checks keep the MRBA60 estimate positive; they can make either NASA product's estimate negative.

| Annual percentage change in mapped area, Western Congolian swamp forests | MODIS MCD64A1 | VIIRS VNP64A1 | ESA MRBA60 |
|---|---:|---:|---:|
| Thirteen March–February seasons beginning 2013–2025 | +1.68% | +1.71% | +6.87% |
| Exclude seasons beginning in 2023 and 2024 | +0.13% | +0.58% | +7.23% |
| Drop each season in turn, full overlap (range) | −1.26 to +4.52% | −0.34 to +4.22% | +5.91 to +7.77% |
| Most recent season vs. previous, area change | −49.9% | −29.6% | −14.8% |

The discrepancy is not simply a different multiplier on every year: the MRBA60-to-VIIRS ratio itself has a positive fitted drift (+2.10% per year across the overlap and +3.30% omitting the two specified seasons). In the sensor-era sensitivity, MRBA60's western slope stays positive separately before the January 2019 transition (+8.17%) and after it (+4.83%), while VIIRS's estimates are negative in each short slice (−4.62% and −2.30%). This does not prove that either sensor is biased or that the product transition caused the discrepancy.

## What this does and does not measure

This is a local comparison of **mapped burned area** for the whole ecoregion, not a count of fires or hectares of peat burned. MODIS-defined forest-only rows within the western swamps give +3.98% per year in the overlap; the other two public ecoregion summaries do not have the same land-cover split. Cloud, vegetation, fire size, observation time, and mapping algorithms can affect satellite records. Shared algorithms or inputs mean these are not three independent estimates of true fire activity. There is no ground truth here to choose the closest product; the western decade-scale trend should carry product sensitivity, not a single precise rate. None of this refutes the earlier increase in active-fire detections, the risk to Congo Basin forests, or a physical climate effect.

## Reproduce

Run `bash replay.sh`. It downloads four checksummed public CSVs (about 98 MB total), then runs standard-library Python. [result.txt](result.txt) gives the console output. The primary statistic is the median of pairwise slopes in log area, converted to an annual geometric percentage. Ordinary least squares on log area is an alternate estimator, not a significance test. Leave-one-season ranges are sensitivity checks, not confidence intervals. Western, eastern and central ecoregions were chosen because [Wimberly et al.](https://doi.org/10.1029/2023GL106240) previously reported pronounced increases in active-fire detections there. [Stouter et al.](https://doi.org/10.1073/pnas.2535035123) discuss detection limitations and the broader fire feedback hypothesis. [Burton et al.](https://doi.org/10.5194/essd-18-8037-2026) compare the products in their regional fire report; the input tables are from [Jones et al., CC BY 4.0](https://doi.org/10.5281/zenodo.21262381). The [MRBA60 methods paper](https://doi.org/10.1038/s41597-026-07959-w) describes its model-adjusted MODIS historical component and its Sentinel-3 component from 2019. This targeted comparison is AI-assisted and has not been externally peer reviewed.
