# A date parser drops one model from the MICA methane replay

**The companion analysis for the MICA methane dataset drops every monthly entry from one of its three complete satellite-based models.** Reading those entries restores 12 years of estimates for 24 countries and territories. In a same-model replay for China, restoring the missing model changes the fitted 2010–2021 growth in total methane emissions from **1.376 to 1.081 Tg CH₄/year per year**, about 21% lower. The direction remains positive.

This is a reproducibility problem in the released example software, not a correction to the authors’ published methane estimates. [Wang et al., §3.2](https://doi.org/10.5194/essd-18-9289-2026) explicitly list the three complete satellite models, including NTFVAR. We have no evidence that the paper’s figures omitted it.

## The mismatch

The [archived data and companion script](https://doi.org/10.5281/zenodo.22699291) contain two inputs for NTFVAR. The surface-only file (exp1) gives months as “10-Jan,” which the reader expects. The satellite-only file (exp2) instead uses “Jan-10.” The reader warns and skips all 3,456 GOSAT rows. A separate header mismatch would still skip posterior agriculture after fixing dates: the file correctly spells “post_agriculture,” while the reader expects “post_agricultrue” as in the surface file.

We ran the unmodified companion CLI with CTE-CH4, LMDZ and NTFVAR, using its expected input filenames. Normalizing only the NTFVAR satellite file’s dates and agriculture header in a staged copy restored 1,152 annual member rows across total and agriculture, prior and posterior (24 countries or territories × 12 years × 4 combinations). An independently written reader agreed with all eight compared before/after estimates in the CLI outputs.

| Country | 2021 total, two models → three (Tg CH₄/year) | 2010–2021 linear trend, two → three (Tg CH₄/year per year) |
|---|---:|---:|
| China | 71.804 → 70.073 | +1.376 → +1.081 |
| India | 38.383 → 36.279 | +0.356 → +0.311 |
| Indonesia | 23.321 → 25.414 | +0.135 → +0.247 |
| Japan | 2.497 → 2.595 | −0.022 → −0.025 |

All averages give equal weight to each model; the same calendar years and monthly completeness rule apply on both sides. We exclude partial-period GEOS-Chem from both sides, as the paper does for its comparison of full-period configurations. The displayed trend is an ordinary least-squares description of an ensemble of model outputs, not a new observational estimate. The replay includes Sen slopes and nominal rank tests for inspection, not as formal inference accounting for serial dependence, shared priors or multiple comparisons.

## Replay

Download these four pinned files from the [MICA Zenodo record](https://zenodo.org/records/22699291): **06_analysis.py**, **03_emis_exp2_NTFVAR.csv**, **03_emis_exp2_CTECH4.csv**, and **03_emis_exp2_LMDZ_total.nc**. Keep the source names in a directory such as **inputs**.

    python -m pip install netCDF4 scipy
    python audit.py inputs
    python audit.py inputs --stage-normalized normalized

The checker verifies the release checksums. It never changes the source files. The second command also writes a fresh, normalized **emis_exp2_NTFVAR.csv** in the indicated directory for the unmodified companion CLI to use. For the baseline CLI, copy the original inputs into a separate directory with their **03_** prefix removed; for the corrected run use the same two unchanged model inputs plus the staged NTFVAR file. The basic CLI invocation for totals is:

    python inputs/06_analysis.py --directory baseline --output baseline-out --experiment exp2 --models CTECH4 LMDZ NTFVAR --countries China India Indonesia Japan --sectors total

The companion also needs its usual pandas, xarray and matplotlib dependencies. To reproduce the agriculture member-row tally, add **03_emis_exp2_LMDZ_sectors.nc** from the same archive to both staged directories under its unprefixed name and use **--sectors total agriculture**.

Source data and the companion code remain in the [authors’ CC BY 4.0 archive](https://doi.org/10.5281/zenodo.22699291); this directory contains original audit code and derived summary numbers only. AI-assisted analysis, checked with both the original CLI and a separate reader. Not externally peer reviewed. No conclusion about sector attribution, atmospheric methane concentrations, or global emissions follows from this code check.
