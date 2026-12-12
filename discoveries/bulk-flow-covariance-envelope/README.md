# The bulk-flow anomaly depends on how measurement errors are shared

Nearby galaxies appear to share a stronger large-scale motion than some standard-cosmology predictions. A [December 2026 study](https://arxiv.org/abs/2612.07462v1) found a roughly 3.1-sigma disagreement for its primary nine-radius profile. It notes that corrections for correlated measurement errors could move the result either way. Here we quantify that sensitivity **without changing any plotted point or any of its error bars**.

Using a linear-theory approximation with cosmological parameters close to HugeMultiDark, the diagonal-error calculation gives **3.09 sigma** with the paper's Gaussian chi-square conversion. A constructive extremal covariance with the same nine marginal errors brings that equivalent down to **1.92 sigma**, while a nested-shell proxy puts it at **4.08 sigma**. Neither covariance is estimated from the actual survey. The error bars alone cannot decide the strength of the disagreement.

## Fixed predictions and fixed error bars

We read the nine purple markers and one-standard-deviation boxes directly from the vector objects in Figure 1, for 40 through 200 h⁻¹ Mpc. At the peak, 140 h⁻¹ Mpc, they give approximately 393 ± 28 km/s. The velocity-component covariance uses the paper's Appendix B linear-theory top-hat integral, an [Eisenstein–Hu smooth transfer fit](https://arxiv.org/abs/astro-ph/9709112), and the [HugeMDPL cosmology](https://www.cosmosim.org/metadata/hugemdpl/). It approximates the simulated predictions, rather than replaying the halo catalog or reproducing its selection. We convert jointly Gaussian components into velocity amplitudes, with analytic means and covariances checked against draws of the three components. The main table removes modes below 2π/(4 h⁻¹ Gpc) in the integral; repeating without that cutoff gives the same conclusion.

| Assumed errors, unchanged marginal standard deviations | Misfit Q | Gaussian-equivalent sigma | Simulated tail probability |
| --- | ---: | ---: | ---: |
| Independent between radii | 26.030 | 3.087 | 0.00263 |
| Nested-shell proxy | 35.646 | 4.076 | 0.000124 |
| Smooth positive correlation plus 20% independent variance | 40.796 | 4.547 | 0.000063 |
| Extremal witness that minimizes the Gaussian misfit | 16.656 | 1.924 | 0.05796 |

For the nested-shell proxy, independent errors contribute to the cumulative, volume-weighted signal in a fixed direction. This yields Cov(i,j) = sᵢ² (Rᵢ/Rⱼ)³ for Rᵢ ≤ Rⱼ and preserves the quoted sᵢ. It is not a model of the full vector estimators or the shared mock corrections. The smooth example uses a Gaussian correlation length of 40 h⁻¹ Mpc. The extremal witness allows negative correlations and is selected from the observed residuals; it is a mathematical sensitivity limit on Q, not a proposed physical error model or an adjusted p-value. The Monte Carlo column treats each listed covariance as fixed and uses Gaussian observational errors with non-Gaussian velocity amplitudes, not the paper's full survey model. These are examples, not bounds on all simulated tail probabilities. No post-selection correction or cosmological parameter inference is attempted.

The earlier [March Cosmicflows-4 paper](https://arxiv.org/abs/2507.22236v3) plotted a corrected central value of about 377 km/s at the same radius. Swapping only to its central profile while holding the December error bars fixed moves the diagonal calculation from 3.09 to 2.94 sigma. This cross-version comparison does not assign a cause to the difference. For the separate literature consensus, retaining the covariance implied by Appendix A.3 instead of using only its diagonal moves the corresponding calculation from 1.89 to 1.74 sigma. Repairing the [two previously identified swapped input uncertainties](../bulk-flow-uncertainty-swap/) changes that comparison to 2.04 versus 1.85 sigma. This is distinct from the [earlier weighted-observer audit](../bulk-flow-likelihood-concentration/), which tested the concentration of simulated observers used for the source-attribution interpretation, not the covariance sensitivity of the profile disagreement.

## Why the lower endpoint is sharp in this model

Let d be the observed profile minus the model mean, S the predicted amplitude covariance, and s the published one-point standard deviations. For any correlation matrix C, the observational covariance is E = diag(s) C diag(s), and Q = dᵀ(S+E)⁻¹d. The variational identity Q = max_w [2dᵀw − wᵀ(S+E)w] gives the lower bound 2dᵀw − wᵀSw − (∑|sᵢwᵢ|)² for every w, because the entries of C have absolute value at most one.

The replay solves a convex residual split subject to |uᵢ| ≤ t and constructs the feasible correlation vvᵀ + diag(1−v²), with v = u/t. Evaluating the ordinary Q with that witness gives the upper endpoint and independently evaluating the lower-bound expression gives the lower endpoint; they agree within 0.00005. This verifies the numerical bracket without relying on a solver's success flag. The misfit depends on projections along several radii, which a list of one-point uncertainties cannot specify.

## Replay

Download the exact [December PDF](https://arxiv.org/pdf/2612.07462v1) as `december.pdf` and the [March PDF](https://arxiv.org/pdf/2507.22236v3) as `march.pdf`. Install numpy, scipy, and PyMuPDF. Run `OPENBLAS_NUM_THREADS=1 python replay.py december.pdf march.pdf`. The script checks file hashes, quadrature convergence, the nested covariance by a second construction, analytic moments against simulation, and the extremal covariance certificate. Source PDFs are not redistributed. AI-assisted independent reanalysis, not externally peer reviewed. It does not establish the true covariance or settle the cosmology.
