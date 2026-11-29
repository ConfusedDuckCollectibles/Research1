# How much do sky measurements alone say about neutrino ordering?

**The sky data used in this preprint favor the normal ordering, but they are not a stand-alone verdict.** Under its own published baseline likelihood, a mass prior shared by both orderings gives at most 15.03:1 odds from cosmology alone. Its evolving-dark-energy likelihood lowers that ceiling to 4.103:1. Ordinary shared priors give smaller odds still.

Neutrino experiments measure the gaps between squared masses. One ordering starts at a lower possible total mass than the other. A sky fit that prefers a small total can therefore favor the lower-floor ordering without actually distinguishing different arrangements at the *same* total mass. We checked how big this effect can get in the inputs used by [Jimenez et al., arXiv:2606.18987v1](https://arxiv.org/html/2606.18987v1).

## What we checked

In the paper's §3.3, a terrestrial ordering preference enters the joint odds through the factor exp(Δχ²/2). The text gives Δχ² = 9.4 and approximates the factor as 21. **The expression and number differ: exp(9.4/2) = 109.947, about 5.24 times 21.** The terrestrial [Esteban et al. analysis](https://arxiv.org/html/2601.09791v2) reports Δχ² of 4.6 without, and 9.4 with, the stated added atmospheric data. The audit cannot determine which factor the authors' numerical integration actually used. Dividing the published HS Table 1 odds by the written expression gives 4.62; dividing by the printed approximation gives 24.18. Neither calculation is a standalone cosmological Bayes factor: prior geometry and the relative weights of the oscillation parameter regions may still be present. No corrected joint odds are asserted.

The printed mass splittings also fail the exact identity Δm²₃₁ − Δm²₃₂ = Δm²₂₁ at the reported central values (by 65.3 and 106.3 × 10⁻⁶ eV² for normal and inverted, respectively). We use the paper's solar and Δm²₃₁ values to construct consistent masses, and repeat the calculation using its quoted inverted Δm²₃₂ as an alternative anchor. The normal mass floor is 58.97 meV; the two internally consistent readings for the inverted floor are 101.04 and 98.92 meV. The ambiguity does not drive the conclusion.

## Matched-prior result

Each row treats the published one-dimensional Gaussian or parabolic profile as a likelihood **proxy**. Splittings are fixed to the consistent Δm²₃₁-anchored values. Support for the lightest mass is 10⁻¹³–0.497 eV for both orderings; the upper end keeps all masses within 0.5 eV in both. Odds here omit the terrestrial ordering penalty entirely.

| Input | Uniform lightest mass | Log-uniform lightest mass | Any shared lightest-mass prior on this support |
|---|---:|---:|---:|
| Jimenez et al., baseline, Eq. 4 | 14.59:1 | 14.07:1 | <15.03:1 |
| Jimenez et al., evolving dark energy, Eq. 5 | 2.56:1 | 2.20:1 | <4.103:1 |
| [Chebat et al.](https://doi.org/10.1088/1475-7516/2026/01/041), evolving dark energy, their DESI DR2 + Planck PR4 profile | 1.60:1 | 1.48:1 | <1.835:1 |
| Chebat et al., same plus DES-Y5 supernovae | 2.30:1 | 2.22:1 | <2.329:1 |

The alternative inverted anchor lowers the first two upper bounds to 12.76:1 and 3.640:1, respectively. A separate flat-total-mass tail calculation, which is not a shared lightest-mass prior, gives baseline 18.93:1 and extended 3.40:1 before the finite-support normalization. The Gaussian proxy itself gives flat-in-total 95th percentiles of 63.93 and 123.28 meV (not the Feldman–Cousins limits). In particular, the paper's extended Gaussian extends beyond both floors.

The bound applies even to sharply peaked, discrete or otherwise unusual shared priors. Write N(m) and I(m) for the two total masses at the same lightest mass and L for the proxy. The ratio of the integrals of L(N) and L(I) under any common prior is a weighted average of L(N)/L(I), with weights proportional to L(I). For a Gaussian with center μ and width σ the log ratio is (I−N)(I+N−2μ)/(2σ²). To bound it over the whole support, split the mass axis into intervals. Bound the increasing sum at the right endpoint. For each signed difference of square roots use its rationalized form and the endpoint giving the larger value. The certificate encloses each square root using integer arithmetic, so the result is an interval bound, not just the maximum of point samples. The three-state constructions in the preprint can instead induce different lightest-mass priors after their splitting constraints, so the ceiling does **not** claim to bound those constructions.

## Reproduce

No dependencies or downloads. Run with Node.js:

```sh
node audit.cjs
node certificate.cjs
```

The first script checks adaptive Simpson quadrature against composite midpoint integration. The second uses integer-square-root enclosures and verifies exact rational thresholds on the log-odds. [Pinned output](results.json) records inputs and results. Sources are the explicit parameters in Jimenez et al. equations 4–5 and Chebat et al. Table 2; we did not redistribute their data or code.

## What this does not settle

This is a calculation and evidence-attribution audit, not a new neutrino measurement or a fit to raw CMB/BAO data. It does not estimate a full Bayes factor with uncertain splittings or the dependence of the sky signal on the individual masses at fixed sum. It does not invalidate independent evidence, such as [Philcox and collaborators' full-shape analysis](https://doi.org/10.1103/sjff-yj2t), or contradict evidence that the normal ordering may turn out to be right. A [separate dark-energy study](https://arxiv.org/abs/2607.24742) illustrates the sensitivity to the data and expansion assumptions. This note was prepared with AI assistance and has not been peer reviewed or confirmed by the audited authors.
