# Can TREEBEARD's published event counts support its reported precision?

**Not under standard model-based Cox inference.** The paper's main analysis reports 22 first heart-failure admissions among 344 people. The printed confidence interval would need at least 582 first admissions to be that narrow under this method, even if every event were maximally informative and both interval endpoints were rounded in the paper's favor. The main combined outcome has the same problem: 33 observed events, but the interval needs at least 380. These thresholds even exceed the number of people in that analysis.

This is a check of the reporting in one pacing study, not a finding that the newer pacing method does or does not work. The counts still favor left bundle branch area pacing in this comparison. The published counts do not tell us the correct adjusted estimates or uncertainty, and the reporting issue does not apply automatically to independent studies.

## Reproduce the check

From this directory run:

```sh
python3 verify.py
node check.mjs
```

The two width checks use only [eight rows of published aggregate numbers](estimates.csv). Python works on the log scale and calculates the lower bound on model-based likelihood-ratio p-values. JavaScript independently searches for the smallest compatible event count on the ratio scale. An optional `python3 check_ties.py` checks the curvature against 2,000 synthetic Breslow and Efron partial-likelihood calculations.

| Analysis and endpoint | Observed first events | Fewest events compatible with printed width |
|---|---:|---:|
| Main: cardiovascular death or heart-failure admission | 33 | 380 |
| Main: heart-failure admission | 22 | 582 |
| Main: cardiovascular death | 11 | 225 |
| Main: any death | 15 | 141 |
| Expanded: cardiovascular death or heart-failure admission | 50 | 338 |
| Expanded: heart-failure admission | 33 | 514 |
| Expanded: cardiovascular death | 17 | 142 |
| Expanded: any death | 21 | 169 |

## Why the bound applies

Let β be the log hazard ratio for a binary pacing strategy. At each event, the treatment coefficient enters the Cox risk-set normalizer as `A + B·exp(β)` with nonnegative A and B (the sums of risk weights in the two groups, other coefficients fixed). Its second log derivative is `p(1-p) ≤ 1/4`, where `p = B·exp(β)/(A + B·exp(β))`. Under Breslow ties there is one such contribution per event, and Efron uses a succession of normalizers with nonnegative adjusted weights. With D events, total observed information in this coordinate is at most D/4. Stratification just partitions the sum. Estimating nuisance coefficients does not increase model-based information for β: its efficient information is at most the corresponding diagonal entry.

Thus the standard 95% Wald interval has log-width at least `4 z / sqrt(D)`, with `z = Φ⁻¹(0.975)`. To allow rounding to the nearest hundredth, the check uses a possible published log-width as large as `log((upper + .005)/(lower - .005))`. The mismatch does not rely on assuming the printed interval was symmetric around the printed point estimate.

The same width limit applies to a conventional profile partial-likelihood interval. Hold nuisance coefficients fixed at their joint estimates. The derivative in β is zero at the maximum, so moving by δ loses at most `D δ²/8` log-likelihood. Profiling can only reduce that loss. Both points `β̂ ± 2 z/sqrt(D)` therefore belong to a 95% likelihood-ratio confidence set using the usual χ² cutoff. At the rounded headline estimates the standard model-based Wald or likelihood-ratio test could not give the published p=.001; the lower bounds are about .464 for the primary combined outcome and .570 for heart-failure admission. These are compatibility bounds conditional on the printed hazard ratios and event totals, **not newly estimated p-values**.

## Sources and limits

- Bertini et al., [Europace, DOI 10.1093/europace/euaf181](https://doi.org/10.1093/europace/euaf181), Table 3 and statistical methods; the [archived full text and supplement](https://europepmc.org/article/PMC/12396185) contain the inputs. Supplementary File 4 supplies the expanded analysis, using its column denominators of 260 and 276. The check does not use individual cases.
- The study's own limitations say that the pacing method was chosen by the implanting physician; its [registry entry](https://clinicaltrials.gov/study/NCT06324682) describes an observational registry. The arithmetic check does not require randomized assignment. The study's results should not be treated as independent randomized confirmation of an effect on admissions.
- This audit addresses ordinary model-based Wald and likelihood-ratio inference from a Cox partial likelihood, not every possible external-information, robust/sandwich, recurrent-event, or resampling procedure. The paper does not provide the fit objects or event times to diagnose the source of the discrepancy or calculate a corrected interval. Clarification would require the actual model specification, covariance estimator, event counts and analysis output. No other trial or clinical guideline is reassessed here.

Research1 used AI assistance to extract public aggregate results, derive the bound and implement the two checks. This audit has not undergone external peer review.
