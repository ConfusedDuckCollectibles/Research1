# A higher mean can make the CMB’s low-correlation tail more common

**Minimizing the average value of the CMB’s large-angle statistic does not maximize the chance of a very low value.** In a full-sky replay at the cutoff used for the comparison in Tyagi et al., changing just the quadrupole and octopole covariances raised the frequency of a low statistic from **0.19% to 2.60%**, even though the mean rose substantially. The example is Gaussian, parity invariant, and has the **same expected power at every multipole** as the Planck baseline. It is a mathematical stress test, not evidence for that covariance on the real sky.

## What is being compared

[Tyagi et al. (2026), §3.4 and Table 2](https://arxiv.org/html/2612.10516v1) compare Gaussian skies with a fixed mean power spectrum. They construct an anisotropic covariance by minimizing the **expectation** of the squared large-angle correlation statistic, $S_{1/2}$. The paper's example improves the fraction of full-sky simulations at or below its masked-sky reference value from 0.20% to 1.47% at $\ell_{\max}=20$. That is a result for that particular optimization, not a bound over all covariance choices. [Pontzen and Peiris (2010)](https://arxiv.org/abs/1004.2706) previously studied rank-one and tuned Gaussian theories for the **cut-sky likelihood density**; we use a different full-sky **cumulative tail** comparison and keep the theoretical mean spectrum fixed instead of fitting a sky template to observations.

We use the [official Planck PR3 minimum-theory temperature spectrum and QML power table](https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/). The official theory gives a mean-spectrum statistic of 34,517 at $\ell_{\max}=100$, about 0.13% above the paper's fiducial CAMB value. The QML table gives 6,776.84, matching the paper's rounded value. The $\ell_{\max}=100$ threshold is 1,388 μK⁴ from the paper's masked SMICA spectrum; the $\ell_{\max}=20$ threshold is 1,336 μK⁴ from its text. In both comparisons we simulate **full-sky** statistics, so the tail fractions are not calibrated cut-sky p-values.

## Change only the two largest-scale covariance blocks

In the real spherical harmonic basis, let $n_\ell=2\ell+1$, let $u_\ell$ be any fixed unit vector, and start with the isotropic block covariance $C_\ell I$. For $\ell=2,3$ replace it by

$$
C_\ell\left[(1-\eta)n_\ell u_\ell u_\ell^\mathsf T + \eta I\right].
$$

Use independent blocks and leave all $\ell\ge4$ unchanged. Every block trace stays $n_\ell C_\ell$. There is no coupling between odd and even multipoles, so the model is parity invariant. For every $\eta>0$ it is positive definite. Its observed power is a weighted sum of independent chi-square variables with one and $n_\ell-1$ degrees of freedom, respectively.

| Model | Fraction at or below 1,336, $L=20$ | Fraction at or below 1,388, $L=100$ | Mean $S_{1/2}$, $L=20$ |
| --- | ---: | ---: | ---: |
| Isotropic Gaussian baseline | 0.193% | 0.222% | 61,507 |
| Two independent rank-one blocks | 2.445% | 2.610% | 167,566 |
| Two low blocks, 5% isotropic covariance mixed in | **2.599%** | **2.793%** | **157,225** |
| Two low blocks, 20% isotropic covariance mixed in | 1.718% | 1.870% | 129,385 |

Each column uses one million simulated skies per model. In an independent million-draw run at $L=100$, the baseline, 5% mixture and 20% mixture produced 0.209%, 2.771% and 1.870%. Means in the table are analytic. These covariances have strongly preferred harmonic directions; they are examples picked for illustration, not fits to Planck or evidence that such directions exist.

A different test retains the **entire isotropic Gaussian marginal distribution** in each multipole separately. Couple five of the octopole’s seven whitened real coefficients with the quadrupole’s five through cross-correlation $\rho$, leaving the last two octopole coefficients and all higher multipoles independent. At $\rho=0.9$ the joint covariance is positive definite and the $L=100$ tail becomes 0.600% despite unchanged marginal power distributions. This example couples even and odd blocks and need not preserve parity. It shows why marginal low-power probabilities do not, by themselves, determine the tail of a statistic that mixes multipoles.

## Closed-form illustration

For an extreme example, set the full real harmonic vector to $g$ times a fixed template whose power at each multipole equals the theoretical Planck value, where $g\sim N(0,1)$. The mean spectrum is again unchanged, but the realized statistic is exactly $S_\mathrm{theory}g^4$. For threshold $t$,

$$
P(S\le t)=2\Phi\!\left((t/S_\mathrm{theory})^{1/4}\right)-1,
\qquad E[S]=3S_\mathrm{theory}.
$$

At $L=100$, this gives **34.57%** at or below 1,388, even though the mean is 103,551. Using separate independent template amplitudes for even and odd multipoles preserves parity and gives **13.97%** by a one-dimensional quadrature checked by simulation. Mixing in a small isotropic covariance yields full-rank cases with the same mean spectrum and still much larger tails. These deliberately extreme examples explain the mathematical distinction; they are not plausible replacements for a cosmological fit.

## What this does not establish

The paper's central conclusion that a low $S_{1/2}$ does not by itself demonstrate broken isotropy is not contradicted. Nor does the reanalysis show that the Galactic mask is unimportant. It shows that a covariance minimizing the mean is not a safe proxy for maximizing the lower tail, and identifies cases where the two objectives rank models oppositely. It does not estimate an upper bound over all Gaussian covariances, recompute Planck map likelihoods, or score these examples against higher-order statistics and the measured sky pattern.

An additional threshold check: of the 2,218 baseline full-sky simulations at $L=100$ that passed the 1,388 threshold, only 265 (11.95%) also had both $D_2$ and $D_3$ at or below their individual masked SMICA values. This is not a contradiction of their strong association: it shows that the two **specific threshold rules** are not interchangeable.

## Replay

Run `python -B replay.py` with NumPy, SciPy and curl. The code downloads and verifies the hashes of the two public Planck tables; no map files are needed. It constructs the Legendre Gram matrix by Gauss–Legendre quadrature and verifies selected entries with adaptive integration. Analytic traces and covariance moments are compared against Monte Carlo. `--fast` reduces each run to 100,000 draws for a smoke test; use the default to reproduce [the numerical results](results.txt).
