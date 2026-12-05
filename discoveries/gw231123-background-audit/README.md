# GW231123 lensing: the public background does not match its documented cut

**Finding.** Five of the 450 released unlensed simulations had network signal-to-noise ratios above the archive’s stated upper limit of 100. Four ranked among the nine simulations that looked most like the candidate lensing signal by this statistic. Separately, released scripts point to a different event threshold than the one shown in the paper. These are reproducibility findings about the public archive, not a determination of whether GW231123 was lensed.

## What was replayed

[Liu et al., arXiv:2611.31389v1](https://arxiv.org/abs/2611.31389v1) report an XPNR base-10 log Bayes factor of **2.84** in Table 1. The red marker in Figure 3 is also at about **2.83–2.84** when measured against the PDF axis. In the [companion archive](https://doi.org/10.5281/zenodo.21787807), `result_scripts/BB_extrapolate.py`, `gpd_fit.py` and `plot_bootstrap.py` instead refer to **6.02**. The released result fields agree with the usual natural-to-base-10 conversion to within 4e-11, so this is not explained by those two fields' units. The scripts as released do not target the paper's endpoint. That is not evidence that the published calculation used 6.02.

The archive README specifies network SNR strictly between 8 and 100. The two-detector branch of `generate_bkg_from_pop/create_snr_filtered_subset_of_the_total_population.py` rejects a row only when its network SNR is both at most the lower threshold and below the upper threshold. That condition does not reject high-SNR rows. Joining `data/results/results_450evs.json` to the released injection parameters by ID finds these five two-detector rows:

| Injection | Network SNR | log10 Bayes factor | Rank of 450, highest first |
|---|---:|---:|---:|
| 444 | 127.43 | 0.68309 | 2 |
| 759 | 156.02 | 0.51402 | 5 |
| 178 | 217.32 | 0.42047 | 6 |
| 81 | 145.53 | 0.31804 | 9 |
| 82 | 186.48 | −0.06903 | 81 |

This confirms a mismatch between accompanying documentation and released rows. It does not establish the full production history or that the paper intended the same upper cut.

## Why it matters

The candidate's 2.84 is above the largest released background value, 1.14951. To illustrate the dependence on that tail, we fit a generalized Pareto distribution by maximum likelihood to the top 5%, using 2.84 for both fits. The model's single-trial tail probability changes from **2.77e-7** to **3.70e-5** when we remove the five rows. Applying the paper's factor of 84 and two-sided Gaussian conversion gives **4.23σ** and **2.96σ** respectively. SciPy and a separately written log likelihood agree. With thresholds at 2.5%, 10% and 20%, the corresponding comparisons are 3.57→3.18, 2.91→2.68 and 2.71→3.09σ. The 20% case moves the other way.

This is a sensitivity check in the same tail family as the archive's alternative GPD script, not a replay of the paper's preferred fit or a corrected significance. Zero raw exceedances give a rank p-value of 1/451 if the candidate and simulations are exchangeable under the null, and a separate one-sided 95% binomial upper bound of 0.00664 for the per-simulation exceedance probability under independent sampling. Neither directly measures the much smaller extrapolated probability. [Cuceu et al.](https://arxiv.org/abs/2611.37154) also examine a separate issue, waveform mismatch; this audit makes no claim about it.

## Reproduce

Use Python 3.11 or later, NumPy and SciPy (tested on NumPy 2.3.5 and SciPy 1.17.0):

```sh
python audit.py --archive /path/to/zenodo_background_scripts.zip
```

Omit the argument to download the 299 MB archive. The script verifies SHA-256, reads the JSON in place, checks the filter without executing archive code, and independently re-estimates the tail. It targets the Table 1 value rather than the different threshold in the released scripts. For a separate visual check, open [Figure 3 in the v1 PDF](https://arxiv.org/pdf/2611.31389v1#page=8) and compare the red marker to the axis. No third-party data or code are redistributed here.
