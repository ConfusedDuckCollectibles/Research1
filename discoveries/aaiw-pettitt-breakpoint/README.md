# Rechecking the sea-ice and ocean-salinity breakpoints around 2016

**The published change-point calculation is not the Pettitt test it is labeled as.** This matters because the supplementary analysis is offered as objective evidence for the timing of an Antarctic sea-ice shift and a later shift in Antarctic Intermediate Water (AAIW). Recomputing the statistic on the plotted traces and on a separately released sea-ice series still puts the sea-ice break near the turn of 2016. It does not reproduce the printed salinity dates or their claimed degree of agreement.

## Two independent ways to see the problem

1. **Read the public code.** The [study-linked notebook at a pinned revision](https://github.com/caskaus/AAIW_sea_ice_work/blob/2fa965bfd737553926bb71619e5b8e6913dfc098/Argo_distribution.ipynb) adds comparisons between each new observation and all earlier ones to the previous total. That is the running sum of differences *within* a growing prefix. Pettitt instead compares all observations on one side of a candidate split with all observations on the other. The sea-ice notebook then picks a local positive peak rather than the stated global absolute maximum.
2. **Check the published plots without using the code.** Supplementary Figures S10 and S11 end with large nonzero values in their middle panels. A proper Pettitt cross-split sum is exactly zero at the end because the second side is empty. Even if the last plotted point is one observation short of the end, its absolute value cannot exceed the series length minus one. S10 ends near −12,000 with about 360 observations; S11 also violates this bound. Separately, S11 labels EN4 June 2017, RG-ARGO September 2017 and IAP February 2018: the earliest and latest differ by **eight months**, not at most three.

For a simple exact test, take the four observations 1, 2, 3, 4. The within-prefix statistic is 0, 1, 3, 6. The cross-split statistic (early value minus late value, in sign units) is −3, −4, −3, 0. These select different points. Our code independently computes the corrected statistic by direct pairs and by full-series midranks, and checks agreement.

## What survives the correction?

| Input | Result with the corrected statistic | Limit |
| --- | --- | --- |
| Sea-ice line in Supplementary Fig. S10 | Last month before the split is approximately Dec 2015–Jan 2016 | Digitized from the smoothed plot, not the original monthly values |
| NOAA/NSIDC Sea Ice Index v4, Southern Hemisphere **area**, 1994–2023 | Split between Dec 2015 and Jan 2016 without smoothing; between Jan and Feb 2016 with the reported-style 12-month centered smoother | A separate published area series; not a byte-for-byte rerun of the paper’s regridding |
| AAIW lines in Supplementary Fig. S11 | Approximate last months before splits: RG-ARGO Dec 2017, EN4 Feb 2018, IAP Jan 2019 | Screening estimates from plotted smoothed traces, not exact dates or statistically independent observations |

Changing the pixel thresholds and slightly shifting the sampled positions gave the same S11 point estimates across six extractions. That does not establish month-level accuracy. The incorrect within-prefix calculation applied to the same picked points recovers the three printed salinity dates to roughly a month and the printed sea-ice date. That is a check on the readback, not an endorsement of that calculation.

The apparent sea-ice break is much less decisive under some allowance for time dependence. In the separate 1994–2023 NOAA/NSIDC series, a sensitivity check that reorders calendar-aligned blocks of raw anomalies and reapplies the smoother gave exceedance fractions of about **0.019, 0.066, 0.033 and 0.076** for one-, two-, three- and five-year blocks, respectively (5,000 draws each). Those are conditional on exchangeability of blocks and are not calibrated p-values for the paper. A 12-month rolling mean produces serial dependence even when the unsmoothed values were independent.

**Scope:** This corrects the documented change-point calculation. It does not invalidate the separate pre/post salinity trend estimates, prove the exact length of an ocean response lag, or settle whether sea-ice loss caused the salinity reversal. Observational products can share measurements; agreement between them is not three independent physical experiments. The study's derived monthly netCDF inputs were not available in the linked notebook repository. The original series should be used before quoting corrected dates to the month or assigning formal confidence. This is an independent, AI-assisted reproducibility audit, not externally peer reviewed.

## Reproduce

Install Python, NumPy, SciPy, Pillow, curl and Poppler's `pdfimages`. Run `bash fetch_inputs.sh`, then `python rank_audit.py` and `for i in {0..5}; do python digitize.py --variant "$i"; done`. The scripts download source materials rather than redistributing images or third-party code. In the digitizer's output, `actual Pettitt` names the *correctly computed statistic on an approximate trace*, not the true physical date. The date shown for the corrected test is the **last** month on the early side of the selected split; the next month starts the later side.

Sources: [Mishra, Gayen and Naveira Garabato, Nature Climate Change (2026), including Supplementary Figs. S10–S11](https://doi.org/10.1038/s41558-026-02758-y); [Pettitt (1979), original test](https://doi.org/10.2307/2346729); [Fetterer et al. (2025), NOAA/NSIDC Sea Ice Index v4](https://doi.org/10.7265/a98x-0f50), Antarctic monthly sea-ice area accessed December 6, 2026.
