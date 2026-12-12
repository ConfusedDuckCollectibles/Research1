# Antarctic Intermediate Water: a reversal is not the same as a persistent trend

**The shift toward denser Antarctic Intermediate Water holds after dropping the first two years of the post-2015 period. The long-run increase in its salinity does not show the same persistence in the plotted record.** In the authors' monthly ensemble time series, changing the starting year from 2016 to 2018 cuts the fitted salinity slope by almost 90%, while the density slope falls by about 17%.

## Question and inputs

[Mishra, Gayen and Naveira Garabato (2026)](https://doi.org/10.1038/s41558-026-02758-y) report that a decline in sea-ice meltwater following the post-2015 shift was accompanied by saltier, denser and deeper Antarctic Intermediate Water (AAIW). The paper reports a post-2015 AAIW core salinity trend of +0.0048 ± 0.0017 g/kg per decade. We asked a narrower question: do the monthly series still trend upward **after** the first two years of the transition? The paper itself uses 2018–2023 as a low-ice period in [Extended Data Fig. 4](https://www.nature.com/articles/s41558-026-02758-y/figures/10); we use the same dates here as a sensitivity window for the plotted trends, not as a claim that 2018 is the true change point.

We independently traced the black ensemble curves from [the publisher's figures](https://www.nature.com/articles/s41558-026-02758-y) (Figs. 3c, 3f, 5c and 5f) and from the embedded figure outputs in the [authors' pinned notebooks](https://github.com/caskaus/AAIW_sea_ice_work/tree/2fa965bfd737553926bb71619e5b8e6913dfc098). These are two renderings, not independent ocean measurements. The [published peer review](https://static-content.springer.com/esm/art%3A10.1038%2Fs41558-026-02758-y/MediaObjects/41558_2026_2758_MOESM2_ESM.pdf) discusses serial correlation; our additional check compares slopes with and without the initial transition years. The notebooks' plotted curves are not a replacement for the gridded fields; this audit does not rebuild the ocean-product ensemble, heat or freshwater budgets, or basin masks.

## What changes when the window starts in 2018?

Estimates below are ordinary least-squares slopes from the **publisher's plotted monthly curves**, per decade, with illustrative 95% intervals allowing residual autocorrelation up to 12 months (HAC). The notebook curves and a Sen slope fit give the same qualitative comparison. These intervals are conditional on the traced ensemble and the fitted linear trend; they do not include common bias between ocean products, uncertainty from choosing the period, or structural uncertainty.

| Quantity | 2016–2023 | 2018–2023 |
| --- | ---: | ---: |
| AAIW salinity, g/kg | +0.00369 [+0.00113, +0.00625] | +0.00042 [−0.00222, +0.00306] |
| Winter Water salinity, g/kg | +0.02975 [+0.01534, +0.04417] | +0.00844 [−0.01380, +0.03068] |
| AAIW core depth, m | +8.92 [+2.74, +15.10] | +5.30 [−2.27, +12.87] |
| AAIW core density, kg/m³ | +0.00856 [+0.00445, +0.01267] | +0.00710 [+0.00238, +0.01181] |

The broad salinity reversal is visible: the reconstructed early-period AAIW slope is negative, and the 2016–2023 estimate is positive. The late-only salinity interval is wide enough to allow either modest freshening or further salinification. The positive late-only density estimate is the clearest evidence here of a continued increase after the initial transition.

As a separate check, we read the annual red markers for the two-product meltwater-transport ensemble in Fig. 2d. The digitized mean is lower in 2018–2024 (96.5 mSv) than in 1994–2016 (118.4 mSv), but the straight-line slope drops from about −42 mSv per decade for 2016–2024 to about +0.5 mSv per decade for 2018–2024 (late-only Sen slope about −7 mSv per decade). This is evidence for a lower level in the plotted red series, not a robust continuing decline within the shorter window. It does not test the independently plotted SOSE series or provide a new estimate of sea-ice forcing.

Together these checks separate a **change in state** from a **steady subsequent rate**. They do not rule out a sea-ice trigger, prove why density kept rising, or establish the future trend.

## Replay

Run `python -B replay.py` with NumPy, SciPy and Pillow. It fetches and hashes three publisher figures and the two pinned notebooks (or uses the files under `inputs/`), tests alternative trace settings, and prints [the table inputs](results.txt). The numerical figures are rounded to reflect figure digitization. No third-party images, notebooks, or gridded records are redistributed. This aggregate audit has not been independently peer reviewed.
