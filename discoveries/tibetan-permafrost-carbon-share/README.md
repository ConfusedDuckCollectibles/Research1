# A reproducibility check on a Tibetan permafrost carbon projection

Wei et al. reported that end-of-century warming of 2.69 °C would increase the deep old-soil carbon contribution by about **16 percentage points**, citing Figure 4g. The pooled line printed in that panel gives **6.19 percentage points** if its *soil-temperature* input is increased by 2.69 °C. Measuring the plotted line from the publisher image independently gives **6.31 points**. Neither calculation is a new regional projection.

## Arithmetic check

The Figure 4g vertical axis measures deep-layer respiration as a percentage of soil respiration. The printed pooled slope is **2.3 percentage points per °C of soil temperature**. The intercept cancels when calculating a change, so 2.3 × 2.69 = 6.187. Allowing the slope to round to 2.3 gives 6.05–6.32 points. None of the four treatment-specific lines gives 16 points at the same input increment; their fitted central slopes give 4.84–8.34 points. The plotted dashed line gives the same order of magnitude independently of its annotation. These are checks of the stated fits, not confidence intervals for the true relationship.

The cited 2.69 °C estimate is for **surface air** on the Tibetan Plateau in 2081–2100 relative to 1995–2014 under SSP2-4.5. The paper does not show how that air-temperature projection was mapped to Figure 4g’s soil-temperature input. For scale only, interpolating between this experiment’s +2 °C and +4 °C air treatments using Supplementary Table 2 gives roughly +2.07 °C at 10 cm and +0.58 °C at 160 cm versus the site control. Those figures illustrate the air–soil distinction; they cannot substitute for a projected regional soil-temperature change at the appropriate depth and time of year.

## What this does not establish

We could not reproduce the stated 16-point change from the figure it cites. A separate temperature mapping, baseline, or calculation could explain the discrepancy if documented. This check does not overturn the measured effects of warming in the plots, settle whether the ecosystem has a true tipping point, or give a replacement for the paper’s 24–47 g CO₂ m⁻² yr⁻¹ projected old-carbon flux. Converting a share into such a flux requires additional information. This short check has not been externally peer reviewed.

## Reproduce

The code uses Python 3 with NumPy, SciPy, and Pillow. The publisher image is fetched separately; it is not redistributed here.

```sh
curl -fL 'https://media.springernature.com/full/springer-static/image/art%3A10.1038%2Fs41467-026-72122-3/MediaObjects/41467_2026_72122_Fig4_HTML.png' -o fig4.png
python check.py fig4.png
```

The script verifies the image checksum, calibrates each axis using four labeled ticks, then estimates the slope from the centers of six black dash components. See [expected.txt](expected.txt). Remeasuring the printed raster is a check of the plotted line, not a new regression on the unavailable raw plot-level data.

## Primary sources

- [Wei et al., Nature Communications (2026)](https://doi.org/10.1038/s41467-026-72122-3), Discussion, Figure 4g, and Supplementary Table 2.
- [Jiang and Zhou, Geophysical Research Letters (2023)](https://doi.org/10.1029/2023GL105427), cited as reference 40 by Wei et al.

OpenAI assisted with the arithmetic, image measurement, and write-up.
