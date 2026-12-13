# How much Arctic winter sea-ice uncertainty do the proxies remove?

A replay of the data and likelihood in [Fu, Osman and Aquino-López (2026)](https://doi.org/10.1038/s41561-026-02123-w) finds that the sediment and historical inputs narrow the uncertainty of the **same ensemble-average quantity**, but by much less than the comparison against the spread of individual models might suggest.

For late-century March sea-ice extent under SSP5, the central 95% range of individual model averages spans **12.41 million km²**. The range of an ensemble average with random, equal-in-expectation weights is already **2.58 million km² before any proxy data are fitted**. After fitting both historical and mid-Holocene inputs, that range is **2.12 million km²**. The like-for-like narrowing is about **18%**, compared with **83%** if starting from the member spread. The authors describe the bands as different quantities; the prior-only comparison is an additional check, not a claim that their plotting code is wrong.

| March sea-ice extent | Individual model width | Prior mean-ensemble width | Updated mean-ensemble width | Like-for-like narrowing |
|---|---:|---:|---:|---:|
| Historical, 1950–1999 | 7.40 | 1.54 | 1.06 | 31% |
| SSP1, 2090–2099 | 6.90 | 1.53 | 1.21 | 21% |
| SSP2, 2090–2099 | 7.35 | 1.62 | 1.18 | 27% |
| SSP5, 2090–2099 | 12.41 | 2.58 | 2.12 | 18% |

Widths are the 97.5th minus the 2.5th percentile in million km². This reanalysis uses decadal averages before taking quantiles, rather than averaging year-by-year quantiles. Under SSP5, the updated mean is 10.38 million km² versus the unweighted mean of 11.00, so the original direction of the central estimate survives.

### Why the two bands differ

For fixed model predictions y and symmetric Dirichlet(1,...,1) weights on n available models, the weighted average has prior variance equal to the population variance of the y values divided by n+1. Each prior draw averages all available projections, rather than selecting a single projection. Our prior-only Monte Carlo check also verifies this identity. As a separate like-for-like comparison, using a discrete member-selection forecast both times, the SSP5 central range spans 13.83 million km² under uniform model selection and 11.95 million km² under the mean updated selection weights. Neither member-selection band is a calibrated prediction interval for the real Arctic.

### An exact duplicate is not neutral

The historical-only likelihood depends on the combined weight of identical model rows. Under the released unit Dirichlet prior, adding one exact duplicate changes that combined coordinate from concentration 1 to concentration 2. On the original simplex, the new posterior is therefore proportional to the original posterior times the cloned model's weight. This follows by integrating over the two possible weights at fixed sum, not from simulation. Splitting the original concentration between replicas instead would preserve the aggregate prior and posterior exactly for truly identical input and forecast rows.

Copying the IPSL-CM6A-LR proxy and forecast rows without adding any observations moved the historical-only SSP5 late-century mean from 10.59 to 10.33 million km². Direct sampling with the extra row and reweighting the untouched fit agreed within 0.002 million km². This is a controlled exact-clone test of the historical stage, not an estimate of how dependence among the real models changes the combined result.

### Replay and limits

Requires Python, NumPy, pandas, openpyxl and a C++17 compiler. Obtain the public source data from the two author repositories and check out the indicated commits:

- [Model-weighting code and workbook](https://github.com/CrystalCYFu/Bayes-paleo-weighting/tree/07fd37b6ffa01d85bf3cc123e4b469b7aedd75bc)
- [BaySIC posterior inputs](https://github.com/CrystalCYFu/PyBaySIC/tree/b3a6ad5e441a9a1f0eb0c0d8ba1b505e650574b4)

Run `OPENBLAS_NUM_THREADS=1 python replay.py /path/to/Bayes-paleo-weighting /path/to/PyBaySIC`. The independent pairwise simplex sampler uses the released likelihood and the released moment approximation for the historical-to-Holocene prior. It uses four seeds per run; individual chain means and full results are recorded in [results.json](results.json). One unavailable model is omitted and the remaining weights are renormalized per draw for SSP1 and SSP5. No source workbooks or third-party code are redistributed here.

The intervals describe a stated ensemble and likelihood. They do not include all structural model error, observation error in the target itself, or emissions uncertainty, and do not test observational coverage or downstream weather projections. The authors' model-as-truth tests are not rerun here. The broader problem of dependence among climate models is established in [Merrifield et al. (2023)](https://doi.org/10.5194/gmd-16-4715-2023) and [Abramowitz et al. (2019)](https://doi.org/10.5194/esd-10-91-2019). This AI-assisted reanalysis has not been peer reviewed.
