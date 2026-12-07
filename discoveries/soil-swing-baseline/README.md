# Rapid soil moisture swings: baseline and carbon-loss arithmetic

**Bottom line.** The published maps reproduce an estimated net annual loss in plant carbon uptake of **240.4094 Tg C** over 2001–2021. Of that, **34.1873 Tg C** (14.22%) is assigned to the compound effect, and **165.4839 Tg C** (68.83%) falls in the dry stages, regardless of which stage came first. The headline frequency increases are approximately reproducible against an early historical reference; comparing future values to a recent historical reference gives smaller relative increases.

## Frequency is relative to the reference period

Take arithmetic means of the 30 annual values in [Yang and Zhao (2026), Fig. 2](https://www.nature.com/articles/s41558-026-02819-2), sheets 2a and 2d. Historical rows use ENS, the published historical ensemble. The late-century rows use their respective scenario series. These are comparisons of the plotted series, not refits to the climate models or reruns with different climatological thresholds.

| Direction | 1950–1979 | 1992–2021 | 2070–2099 low emissions | 2070–2099 high emissions | High vs early | High vs recent |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Dry to wet | 0.06810 | 0.07527 | 0.08553 | 0.10200 | +49.78% | +35.52% |
| Wet to dry | 0.03830 | 0.04337 | 0.04490 | 0.05107 | +33.33% | +17.76% |

Frequency units are events per year in the plotted global-average series. The analogous low-emissions increases are +25.60% and +17.23% relative to early historical values, versus +13.64% and +3.54% relative to recent values. The 1950–1979 comparison matches the abstract's approximate 50% and 30% increases to its stated precision. Changing the point of comparison does not change any late-century frequency, or make the comparison a model-only attribution.

## Carbon uptake: net and offsetting map cells

We sum the signed cell values, not area-weighted averages or the display color levels. The workbook labels the quantities as already integrated per cell in units of 0.01 Tg C/year in Fig. 3 and 0.001 Tg C/year in Fig. 4. Land-cover inset means are separate statistics and are not added.

| Tg C/year | Dry to wet | Wet to dry | Total |
| --- | ---: | ---: | ---: |
| Full events, Fig. 3 | −171.08560 | −69.32380 | −240.40940 |
| Dry stage alone | −119.26460 | −46.21930 | −165.48390 |
| Compound cells below zero, Fig. 4 | −40.21042 | −46.81097 | −87.02139 |
| Compound cells above zero, Fig. 4 | +19.59967 | +33.23442 | +52.83409 |
| Net compound, Fig. 4 | −20.61075 | −13.57655 | −34.18730 |

The signed wet-to-dry compound map has the larger sum of negative cells, but stronger positive offsets make its net effect smaller. Positive cells offset 60.7% of the magnitude of negative cells across the two maps. These are sums of published **cell-level annual estimates**, not independently observed gross positive and negative event effects. Fig. 4 has 1,014 and 552 additional cells, respectively, outside the Fig. 3 support. They contribute a combined +0.84453 Tg C/year; restricting Fig. 4 to the Fig. 3 support changes the ratio to 14.57%, still near the reported 15%.

This reproduces quantities from the released figure data and tests two interpretation choices. It does not recompute the event catalogues, climatology, counterfactual GPP or uncertainty; it cannot establish that all anomalies are caused by swings or that they are equivalent to carbon-storage or crop-yield losses. The authors’ ZIP has a detector that expects prepared daily inputs, but does not include such prepared inputs or a raw-to-GPP pipeline. The comparison should not be treated as a new projection.

## Reproduce

Download the authors’ [Zenodo release](https://doi.org/10.5281/zenodo.24448228), then run from this directory with Python 3:

```sh
python replay.py Rapid_soil_moisture_swings.zip
```

The replay checks the archive hash and parses XLSX XML directly with the standard library. An independent read with openpyxl and floating-point summation agreed at the shown precision. The source archive is not redistributed here.
