# Two bulk-flow error bars were swapped in the literature consensus

[Duangchan et al., *Quantifying the local bulk flow anomaly with ΛCDM predictions*, v1](https://arxiv.org/abs/2612.07462v1) combine 16 published estimates into a profile of nearby galaxies' collective motion. Two uncertainty values from [Whitford, Howlett and Davis (2023), Table 3 and abstract](https://doi.org/10.1093/mnras/stad2764) are transposed in the compilation. The mistake is present **both in the input plotted in Figure 6 and in the resulting smoothed profile used in Figure 1**, not just in the printed table.

| Estimator and effective depth | Original source (km/s) | Consensus input (km/s) |
|:--|--:|--:|
| Kaiser maximum likelihood, 49 Mpc/h | 408 ± 165 | 408 ± 108 |
| Peery minimum variance, 173 Mpc/h | 428 ± 108 | 428 ± 165 |

The central values were not swapped. The source also states that the estimate at 49 Mpc/h is consistent with ΛCDM and reports a much larger discrepancy for the deeper estimate; those original tests are separate from the later smoothed consensus.

## Replay and repair

We extracted the centers and half-heights of the 16 black input bars and nine green projected bars from the vector PDF in the arXiv source archive. The same nine projected bars occur in the center of Figure 1, agreeing within 0.00004 km/s after coordinate conversion. The extracted input agrees with all 16 rounded Table 1 rows. In particular, the plotted input reproduces the swap.

Replaying Appendix A's Gaussian process with those inputs reproduces all nine plotted means and standard deviations within 0.00022 km/s using inferred kernel amplitude 203.578 km/s, prior mean 370.958 km/s, and length 20.000 Mpc/h. The fitted values agree with Figure 6's rounded 204 and 371 labels; the prose rounds them to 200 and 370. The arithmetic raw mean and largest raw uncertainty of the 16 visible inputs are instead 344.144 and 184.440 km/s, so the provenance of the figure's chosen prior level and amplitude is not recovered by taking these literal summary statistics. This replay recovers the numbers used by the figure; it does not infer a preferred prior.

Swapping the two uncertainties back, with the other inputs and recovered hyperparameters held fixed, gives:

| Depth (Mpc/h) | Fig. 1/6 mean ± SD (km/s) | After correcting the swap (km/s) |
|--:|--:|--:|
| 40 | 340.70 ± 54.90 | 333.63 ± 56.46 |
| 140 | 354.53 ± 63.81 | 352.47 ± 63.24 |
| 160 | 346.47 ± 76.38 | 354.87 ± 67.17 |
| 180 | 406.42 ± 113.95 | 421.60 ± 93.02 |
| 200 | 416.47 ± 60.08 | 417.41 ± 59.95 |

At 180 Mpc/h the corrected central value rises by 15.18 km/s and its projected SD falls by 20.92 km/s. The 200-minus-140 change is 64.93 ± 86.32 km/s under the corrected, original diagonal-input-noise model, computed with the full GP covariance between the two predictions. This difference alone does not establish a steady physical increase in flow with radius. Several inputs reuse Cosmicflows catalogues; the underlying cross-estimate measurement covariance is not known here. We did not rerun the 100,000-observer ensemble, recalculate the paper's 1.7σ result, or update its claims about the origin of the flow. The figure audit concerns the literature compilation, not either individually reconstructed profile.

Run `python3 replay.py` with NumPy for the rounded-input check. Run `python3 vectors.py` with NumPy, SciPy and PyMuPDF for the exact source-vector replay; it obtains the pinned v1 source archive if absent and checks the two PDF digests. The fixed-profile values and its covariance are also verified using a separate Cholesky reconstruction. [Numerical output](results.txt).
