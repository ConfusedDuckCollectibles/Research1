# The SN Iax width–luminosity split: normalize before comparing models

[Zimmerman et al.](https://www.nature.com/articles/s41550-026-03024-z) describe a possible opposite trend in very faint type Iax supernovae: the fainter members may fade more slowly after peak. The data have that direction in both bands, but **the large published r-band information-criterion preference for two trends comes from a split score that does not normalize as a probability density**. Correcting the likelihood removes that information-criterion preference. This does not dispute the discovery or classification of SN 2024vjm.

## Where the extra evidence enters

The authors' [released Figure 4 script](https://github.com/erezimm/SN2024vjm/blob/e9e9765bbddfb2a8aad268037c8db824c3f61e1c/scripts/fig4_Width_single_vs_split.py) puts an event into the bright or faint group **using its observed peak magnitude Y**, then scores it against that group's fitted Gaussian. For a fixed decline rate and fixed errors, the resulting two-branch function assigns bright Gaussian density below the split and faint Gaussian density above. Across all possible Y this integrates to

```
Z = P_bright(Y ≤ cut) + P_faint(Y > cut),
```

not one. At the released-style best fits Z was **1.75–2.00 in r** and **1.69–2.00 in B** across the input rows. A normalization is required before comparing this score to a one-Gaussian likelihood. The raw split's advantages include +13.59 and +6.63 log-score units of excess mass, respectively. Independent quadrature verifies the excess; the fit uses the exact normal CDF.

We let each model refit from multiple starting points and divide the two-branch density by Z for each row. This is one coherent two-line model for the same observable, not a uniquely correct physical model of supernova populations. All cuts, inputs, and default error floors match the released script. A second optimizer agrees on the normalized in-sample scores.

| Band | Objects (faint) | Raw ΔAICc | Normalized ΔAICc | Raw ΔBIC | Normalized ΔBIC |
|---|---:|---:|---:|---:|---:|
| r | 20 (8) | −25.01 | +2.12 | −26.98 | +0.15 |
| B | 10 (5) | +6.07 | +19.19 | −17.02 | −3.90 |

Negative differences favor the split. The released deltas appear in the paper’s [public peer-review record](https://static-content.springer.com/esm/art%3A10.1038%2Fs41550-026-03024-z/MediaObjects/41550_2026_3024_MOESM2_ESM.pdf), in the authors’ response on the inverse-Phillips trend. In r, the original strong preference becomes effectively a BIC tie and a small-sample AICc preference for one line. B retains conflicting criteria, and neither band has enough objects to infer a physical population boundary on this basis. The normalized r slopes remain positive for bright events (+3.47) and negative for faint ones (−2.06); normalization did not erase the descriptive pattern.

## Checks beyond the in-sample comparison

- Leaving one object out at a time, the normalized split scored better on 7 of 20 r-band objects, but its summed predictive log score was **10.60 lower** than the single trend. Increasing the decline-rate error floor from 0.005 to 0.05 magnitudes still favored one line on total held-out log score by 9.46 in r. B also favored one line on total held-out score, but the magnitude of that result was dominated by a few tiny-error extrapolations and was sensitive to the floor; we do not interpret it as a precise evidence ratio.
- Varying the r cut from −15.50 to −14.50 in 0.25-mag steps leaves normalized ΔAICc at +1.12 to +2.21 and ΔBIC at −0.86 to +0.23. None reproduces the original strong preference.
- Pearson correlations within the faint subgroup are −0.674 (r) and −0.686 (B) in the released inputs. Fixed-subgroup two-sided permutation p-values are 0.071 and 0.192. These are descriptive checks; they do not adjust for a searched cut or errors shared by peak and decline rate.

Among 2,048 matched null draws per band, the raw-score bootstrap produced add-one tail probabilities 0.0035 in r and 0.103 in B; the normalized-score bootstrap gave **0.107 in r** (211 of 1,988 eligible draws; Monte Carlo 95% interval 0.093–0.121) and **0.192 in B** (356 of 1,854; 0.174–0.211). The eligibility rule matches the released procedure: each side must have at least three points and the cut is reapplied to every draw. The published bootstrap was already a useful calibration of its chosen raw statistic; this check shows that the evidence is sensitive to using a proper predictive density instead. Neither calibration addresses unknown sample-selection effects.

The analysis tests a proposed population pattern, not the Euclid progenitor brightness limit, spectra, or interpretation of the individual supernova. Measurement-error covariance, unobserved selection effects, and uncertainty about where to split remain outside this check. A pre-specified test on a larger, independent sample would be more informative.

## Replay

Obtain the two comparison CSVs pinned to the author's repository, then use Python with NumPy and SciPy (checked on NumPy 2.3.5 and SciPy 1.17.0):

```sh
base=https://raw.githubusercontent.com/erezimm/SN2024vjm/e9e9765bbddfb2a8aad268037c8db824c3f61e1c/data/comparison
curl -fLsS "$base/Iax_r_band.csv" -o Iax_r_band.csv
curl -fLsS "$base/Iax_B_band.csv" -o Iax_B_band.csv
sha256sum -c inputs.sha256
OPENBLAS_NUM_THREADS=1 python audit.py
OPENBLAS_NUM_THREADS=1 python audit.py --floor .05
OPENBLAS_NUM_THREADS=1 python verify.py
OPENBLAS_NUM_THREADS=1 python bootstrap.py --draws 2048
```
