# How DESI can constrain a signal without constraining what caused it

Imagine turning up a signal while turning down the detector's sensitivity. The detector can keep seeing nearly the same thing. We traced out that tradeoff in the public DESI DR1 galaxy-clustering model for **compensated isocurvature perturbations** (CIPs), fluctuations that trade ordinary matter against dark matter without initially changing their total density.

**Result:** We construct explicit fits along a continuous family of CIP amplitudes $A$ from 500 through the paper's prior ceiling near 2,690. Every member scores $\chi^2\leq100.99$ on the released 104-point data vector, versus 97.22 for our best fit found numerically. That is a raw difference of at most 3.77, or 2.42 if the same covariance inflation used by the paper for its mock-calibrated likelihood is applied to this comparison. This is a likelihood comparison, **not a confidence interval**. The family approaches a finite likelihood penalty even if the mathematical template is extrapolated past its published prior. This does not establish that such large amplitudes are physical or consistent with other observations.

## What the paper does and does not claim

[Sabiu, Yoo and Paudel, §5.3](https://arxiv.org/html/2612.07674v1) report a 95% posterior upper limit of 0.013 on the *product* $B_{L,\Delta}^2 B_{\rm CIP}$, not on the primordial amplitude by itself. We reproduce the reported product limit with the [authors' package](https://github.com/csabiu/cip/tree/231695120042ace74b37b7e10d36fa260631dbba). The authors already explain the degeneracy. The contribution here is an explicit numerical witness across an entire high-amplitude interval, with two independent calculations of its predicted data vector and score. It is not a new detection or a claim that the paper's product limit is wrong.

The paper also gives the illustrative bound $A<215$ by inserting the theoretical benchmark $B_{L,\Delta}=2.6$ into its marginal product limit. Inserting a constant in a marginal posterior bound isn't the same procedure as rerunning the fit with that constant fixed. A direct profile on the released likelihood gives a useful scale comparison:

| Fixed amplitude $A$ | Both responses free: $\chi^2$ found | Luminosity response fixed at 2.6: $\chi^2$ found |
| ---: | ---: | ---: |
| 0 | 99.86 | 99.98 |
| 215 | 98.29 | 99.90 |
| 250 | 98.14 | 104.11 |
| 360 | 97.57 | 176.02 |

The best fit with luminosity response fixed scores 98.52, near $A=113$. These are numerical optimization results, without a formal global certificate or profiled-interval calibration. They show that fixing the luminosity response changes the inference sharply; they do not supply a replacement Bayesian 95% limit.

## Continuous witness

In the released template, the scale-dependent terms are linear in each response $B_{X,\Delta}$, while the CIP coefficients are $B_{X,\Delta}^2 B_{\rm CIP}$, for $X=n,L$. The paper's conversion is $B_{\rm CIP}=2\pi^2 A_s A^2$ for $A_s=2.1\times10^{-9}$. For $s=3500/A$, use

$$
(B_{n,\Delta},B_{L,\Delta})=s(-0.1145731783,0.1480350468).
$$

Hold the other nuisance parameters at the values in the checker. The two CIP products are then constant, and the linear response contribution is multiplied by $s$. The full data residual is affine in $s$, so its squared norm under any fixed inverse covariance is a convex quadratic. The computed coefficients are approximately $100.9868-1.07483s+0.0837043s^2$. On $0\le s\le7$, its maximum is at $s=0$. This proves the stated score bound for the specified family, without interpolation between numerical optimizations. The auxiliary cap $B_{\rm CIP}\le0.3$ means that only amplitudes up to about 2,690 fall inside the source fit's prior. $A=3500$ here is a mathematical reference for building the family, not an allowed sample under that prior.

Scope: uses the released LRG W1 luminosity and number multipoles, templates and jackknifes; not a recount of galaxy pairs. Finite precision, template validity, the published modeling assumptions, and the lack of calibrated frequentist coverage limit interpretation. There is no new result about CMB data.

## Replay

Requires Python, NumPy and SciPy. Download the pinned source and run from this folder:

```sh
git clone https://github.com/csabiu/cip.git cip-source
git -C cip-source checkout 231695120042ace74b37b7e10d36fa260631dbba
OPENBLAS_NUM_THREADS=1 python check.py cip-source
OPENBLAS_NUM_THREADS=1 python profile.py cip-source least
```

`check.py` uses the published likelihood and a separate implementation with SciPy grid interpolation and a fresh double-precision covariance calculation. The arithmetic differences are below 0.002 in $\chi^2$ and do not affect the rounded result. `profile.py` optionally accepts `lbfgs` instead of `least`; it is slower and the template's piecewise interpolation can cause small optimizer differences. The explicit family and its score bound don't depend on rerunning the optimizer.
