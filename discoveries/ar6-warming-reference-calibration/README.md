# How sensitive is the regional-warming calibration to its benchmark?

**The published 90.0% pooled coverage reproduces. It falls to 84.8% when the realization being tested is removed from the model-average target.** The preferred estimator still leads in mean accuracy across regions under that alternative, but the calibration depends on how the target is defined.

[Li et al., Nature Climate Change (2026)](https://doi.org/10.1038/s41558-026-02790-y) tested regional warming estimates against 45 simulated histories, three from each of 15 climate models. Prediction for a particular simulated history used a model prior that excluded that history's entire model. The scoring reference, however, was the mean of the **three** realizations from the excluded model, including the realization supplied as the simulated observation. We replayed the scoring from the [authors' archive](https://doi.org/10.5281/zenodo.22715718) and the journal's Figure 4 source data. We then held predictions fixed and evaluated them against the average of just the two unused realizations of the same model.

| Preferred method: regional plus global land observations | Three-member reference, as published | Two unused members |
| --- | ---: | ---: |
| Mean confidence ratio across 46 regions (higher is better) | 7.819 | 6.470 |
| First among seven schemes, by region | 21/46 | 17/46 |
| Coverage after fixed 1.31 interval expansion | 1,863/2,070 = 90.00% | 1,755/2,070 = 84.78% |
| Regions with measured coverage below 90% | 20/46 | 36/46 |
| Pooled multiplier required for 90% coverage in this same pseudo-world sample | 1.310 | 1.608 |

Both the confidence ratio and fixed-factor coverage match all 322 Figure 4 entries before changing the benchmark. The article text reports mean 7.3, and 23 first-place and 9 second-place regions. The released figures instead give 7.819, 21 first and 11 second; the total number placing in the top two is unchanged. The journal's November 18 correction concerns an observational-availability color-scale label, not these scores.

Refitting only the coverage multiplier on 14 models and scoring it on the unused fifteenth gives pooled held-out coverage of **89.57%** with the original reference and **89.66%** with the sibling reference. This suggests the sibling benchmark can be recalibrated within these simulations. Resampling whole models, keeping each model's three runs and all regions together, the descriptive 95% percentile interval for the change at fixed factor 1.31 is **−6.96 to −3.53 percentage points**. Neither treating the 2,070 cells as independent nor interpreting these figures as real-world repeated-sample coverage is justified.

## Separate check of skill with a noisy target

The two-sibling average uses fewer simulations and is itself noisier. Removing the test realization also removes its possible shared internal-variability contribution to the prediction and reference. The coverage change does not separate these two effects. As a different check, for prediction m, score the product (m−a)(m−b), where a and b are the two unused sibling outcomes. If siblings are conditionally independent realizations with the same forced expectation, the product averages to squared prediction error against that expectation without adding sibling measurement variance. This is an absolute-temperature loss, not the article's normalized loss.

That check also ranks the preferred scheme first on pooled loss: root losses are **0.305 °C** for regional plus global land observations, versus **0.355 °C** for the next-best scheme (region plus surrounding regions on its continent) and **0.442 °C** for the raw prior. The preferred scheme leads in only 19 of 46 individual regions on this metric. Model-block resampling illustrates substantial uncertainty in some comparisons; these are not independent draws of climate models from a defined population.

## What “indistinguishable from a 1.5 °C world” does and does not show

In the [published remaining-warming intervals](https://www.nature.com/articles/s41558-026-02790-y), all 46 regional 90% intervals for additional warming to the modeled 1.5 °C global threshold include zero, as the paper indicates. That is not an equivalence test: for illustration, **none** fits entirely inside ±0.20 °C and **five** fit inside ±0.30 °C. The central estimates all show additional regional warming (0.080–0.328 °C). In the corresponding 2 °C calculation, 43 of 46 regional intervals have positive lower bounds. These checks do not revise observed temperatures or refit physical projections.

## Replay

Run `python3 fetch.py`, `python3 calibration.py`, then `python3 verify.py` with NumPy and openpyxl. The downloader checks the exact archive and spreadsheet hashes (about 137 MB total). The reader materializes published arrays using restricted, passive stand-ins; it does not execute the upstream notebooks. The scalar verifier checks every source-data cell for the two reproduced metrics and independently checks the cross-product loss. See [results](results.txt).
