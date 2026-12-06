# How much does Gaia's dormant-black-hole origin inference depend on individual systems?

**The published origin model still favors two formation channels if you drop any one of the 24 fitted systems. Drop the two most influential systems for either comparison, and the support becomes much weaker.** We recovered the individual likelihood ratios from the paper's vector figures, then reran the comparisons with different subsets. No population simulation or Gaia orbit was refit.

The input is [Marín Pina et al., arXiv:2612.04307v1](https://arxiv.org/abs/2612.04307v1), which compares isolated-binary and star-cluster formation templates against objects in the [Gaia DR4 dormant-black-hole catalogue](https://arxiv.org/abs/2612.04279v1). The paper uses 24 of the 26 catalogued systems for its population fit. The results below test those two particular templates and the paper's prior, not every physically plausible formation scenario.

| Reanalysis | Log Bayes factor: mixture vs isolated only | Log Bayes factor: mixture vs cluster only |
| --- | ---: | ---: |
| All 24 fitted systems | 5.13 | 8.37 |
| Worst single deletion | 3.34 | 5.35 |
| Worst two deletions | 1.91 | 2.85 |
| Worst three deletions | 0.97 | 1.17 |

The two columns minimize separately and need not drop the same objects. The worst single deletions are BH16 and BH17, respectively. These are influence tests, not evidence that either object is unreliable. Summing prediction scores across held-out systems also favors the mixture: the total held-out log predictive advantage is **5.19** over isolated-only and **8.43** over cluster-only. The logarithms are natural; a positive log factor favors the mixture.

The paper excludes BH4 and BH21 because its templates do not cover them. As a separate stress test, adding *two hypothetical* detections to the unchanged likelihood with arbitrarily unfavorable odds still leaves log factors of at least **4.06** and **6.81**, respectively. This does not model the actual excluded systems or a revised detection selection. It says the omissions alone do not undo the result if the existing fitted model is otherwise unchanged.

## The source-mix estimate and the intrinsic majority are different claims

The paper's estimate of roughly **71% cluster origin across the underlying population** comes from its estimate that cluster-origin systems are only **31% as detectable** as isolated ones. The median fraction among *detections*, under the original model and prior, is about **43%**. Holding the two detected-domain templates fixed, retaining the uniform prior on the intrinsic fraction, and varying only the relative detection efficiency, the probability of an intrinsic cluster majority falls below one-half at an efficiency ratio of about **0.94**. The two-channel comparison remains favorable across that sensitivity range. This is a controlled sensitivity calculation, not a measurement of the correct efficiency.

## How the figures reveal the likelihood

Let `r_j` be the ratio of the cluster and isolation likelihood contributions for system `j`, and let `theta` be the underlying cluster fraction. An endpoint `c_j` in the paper's Figure 2 is the conditional cluster probability at the corresponding 16th or 84th percentile of `theta` shown in Figure 1. Conditional probability is monotone in `theta`, so its odds recover `r_j`:

`r_j = (c_j / (1 - c_j)) * ((1 - theta) / theta)`.

Two independently read vector sources (MuPDF and Poppler/Cairo) agree, and the lower and upper bars separately recover the same factors. Figure 1 independently provides the detection-efficiency ratio from the two shaded intervals. Numerical quadrature and a separate positive polynomial expansion in the detected fraction agree on the reproduced Bayes factors. The posterior median and central interval also match the reported values.

Writing `f` for the cluster fraction among detections and `u_j = r_j / rho`, the likelihood relative to isolation-only is the product of `(1-f) + f*u_j`. It increases with every `u_j` at every `f`, so dropping the largest odds gives the exact worst deletion of a given size. Relative to cluster-only, each factor is `f + (1-f)/u_j` and the worst deletion drops the smallest odds. The calculation checks this against every one-, two- and three-object deletion. For an added object, the corresponding worst factors are `1-f` and `f`; integrating their powers gives the hypothetical-addition bounds.

**Limits:** This is a readback of the published conditional likelihood, not independent evidence for the true physical origin of any binary. It does not vary orbital measurements, binary-evolution physics, natal kicks, spatial selection or the fitted populations. Alternative physical scenarios remain open; see for example [Mapelli et al.'s natal-kick and isolated-binary model study](https://doi.org/10.1051/0004-6361/202660419). AI-assisted, not externally peer reviewed. No third-party figures or data files are redistributed.

## Reproduce

Run from this directory with Python, NumPy, SciPy, PyMuPDF and Poppler's `pdftocairo`:

```bash
curl -fsSL https://arxiv.org/pdf/2612.04307v1 -o 04307.pdf
python extract.py
python verify_svg.py
python mixture_audit.py
```

`extract.py` writes local factor estimates from the public PDF. They are reconstructed rather than unpublished original data, and apply to version 1 of the paper.
