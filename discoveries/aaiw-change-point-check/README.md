# Published Antarctic salinity change-point curves fail an endpoint check

**Independent check of a published figure; not peer reviewed.** Figures from a study of Antarctic Intermediate Water are consistent with the broad observation that its core freshened and then became saltier across the two fixed windows. This note finds a separate problem: the captioned change-point statistic for two of the three ocean products cannot have the values plotted near the end of the stated monthly record. The labels also span eight months, not at most three as stated in the supplement. This does not reject the fixed-window trend reversal, establish the actual change date, or determine its cause.

## An exact bound

Mishra, Gayen and Naveira Garabato's [paper](https://doi.org/10.1038/s41558-026-02758-y) reports post-2016 salinification. Page 13 and Fig. S11 on page 15 of the [public supplement](https://static-content.springer.com/esm/art%3A10.1038%2Fs41558-026-02758-y/MediaObjects/41558_2026_2758_MOESM1_ESM.pdf) describe a Pettitt test of the 12-month-smoothed monthly series over the Argo era. For the conventional signed [Pettitt statistic](https://doi.org/10.2307/2346729), each pair straddling a candidate split contributes -1, 0 or +1. If there are j months on the left and N−j on the right, its magnitude is at most j(N−j), and the cumulative statistic must be zero after the final observation. Equivalently, if r_i are the ranks (average ranks for ties), the statistic is the sum of 2r_i−(N+1) through the split; the full rank sum cancels. Neither autocorrelation nor smoothing alters this algebra.

Give the plot extra allowance: a 21-year series (N at most 252), and as many as **three** monthly observations to the right of the late-2023 pixel checked here, just before the 2024 tick. Then the magnitude cannot exceed **747**. Reading the labeled middle panel at that location with two renderers gives:

| Product | Approximate plotted U (two renders) | S11 breakpoint label |
|---|---:|---|
| EN4 | +556 to +616 | June 2017 |
| IAP | −1,613 to −1,552 | February 2018 |
| RG-ARGO | +3,006 to +3,147 | September 2017 |

These ranges reflect raster readings, not statistical intervals. Even a conservative magnitude of 2,800 for RG-ARGO requires at least 12 observations to the right, inconsistent with the stated 2004–2023 window or the terminal 2024 tick as plotted. Under the described test and plotted dates, changing the sign convention, omitting the last split, or shifting the alignment by a month does not explain this. Separately, June 2017 to February 2018 is **eight months**. June to September alone is three months.

## How to check

Download the linked publisher supplement and run `python certify.py FILE.pdf` (Python 3 with NumPy, Pillow, and Poppler's `pdftocairo` and `pdftoppm`). It prints the figure readout; the algebraic bound is independent of digitization. Alternatively, inspect the middle panel in Fig. S11 and compare the heights of the IAP and RG-ARGO lines just before 2024 with its tick marks. The supplement itself is not redistributed here.

There may be an unreported plotting transform, an extended comparison series, or a mismatch between the statistic drawn and the statistic used for the quoted dates. The publicly linked notebooks at [commit 2fa965b](https://github.com/caskaus/AAIW_sea_ice_work/tree/2fa965bfd737553926bb71619e5b8e6913dfc098) did not provide the Fig. S11 calculation or numerical curves needed to distinguish these possibilities. The appropriate check is to release the monthly input and the untransformed test curve, and to evaluate timing uncertainty with serial dependence accounted for. This note does not recompute the reported significance or any salinity trends and says nothing about trends after the plotted record.

Prepared with OpenAI assistance. No external peer review or author confirmation.
