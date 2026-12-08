# Planck polarization check of an early ionization flash

**Reproducibility analysis, not externally peer reviewed.** One proposed explanation for a disagreement between galaxy surveys and the microwave background is that the first stars briefly ionized a substantial amount of gas very early. That flash can hide from one measurement of moving electrons. We tested the **same published history** against a different measurement: how those electrons polarized the microwave background.

The flash history gives a substantially worse fit than the paired no-flash history in both public Planck polarization reductions. The difference is mostly away from the very largest angular scales. Holding the high-multipole amplitude proxy fixed rather than the primordial amplitude makes the difference larger, not smaller.

## Model-to-data comparison

We extracted the mass-weighted hydrogen ionization curves in [Bansal et al., arXiv:2611.16005v1, Figure 1](https://arxiv.org/html/2611.16005v1), used their prescription for singly ionized helium and a late helium transition, and ran [CLASS](https://github.com/lesgourg/class_public) at the cosmology listed in [Tan & Komatsu, §II](https://arxiv.org/html/2510.19647v2#S2). A direct optical-depth integral and CLASS agreed to better than 0.0002 across the released runs. Two PDF renderers agreed on each recovered curve to within 0.015 PDF points vertically after interpolation. All source downloads are pinned by SHA-256.

Numbers below are increases in minus twice the log likelihood relative to the corresponding no-flash curve. The table fixes the high-multipole amplitude proxy A_s exp(−2τ). It is **not** a complete high-multipole likelihood fit.

| Ionization history | Replayed τ | PR3 ℓ=2–29 | PR3 ℓ=7–18 | PR4 ℓ=2–30 | PR4 ℓ=7–18 only |
|---|---:|---:|---:|---:|---:|
| Paired no-flash | 0.059150 | 0 | 0 | 0 | 0 |
| Published fiducial flash | 0.095564 | +29.71 | +23.45 | +42.71 | +36.60 |
| Published extended minihalo history | 0.094174 | +23.12 | +13.88 | +31.98 | +16.56 |
| Fiducial flash increment scaled to τ ≈ 0.09 | 0.090045 | +23.15 | +18.27 | +28.38 | +23.97 |

PR3 uses [SimAll EE](https://doi.org/10.1051/0004-6361/201833910), with the [Cobaya tabulation](https://github.com/CobayaSampler/planck_native_data/releases/tag/v1). PR4 uses [LoLLiPoP lowlE](https://github.com/planck-npipe/lollipop) with the published cross-spectrum and covariance. Planck PR3 and PR4 reuse observations: **do not add their scores** or treat them as independent observations. PR4 subset scores use their own covariance submatrices and are not additive. At fixed A_s, the full scores for the published flash are +26.82 (PR3) and +36.71 (PR4). Keeping only ℓ=2–6 also penalizes the flash, but by much less: +4.83 and +7.26. Redshift-node spacing and the late helium transition were both varied. No significance in σ or posterior odds is inferred from these fixed-model scores.

## What is new, and what is not

[Tan & Komatsu](https://arxiv.org/html/2510.19647v2#S3) already identified the importance of intermediate multipoles. [Upadhyay, Ferreira & McDonough](https://arxiv.org/abs/2609.24989) fitted a parameterized flash to full Planck releases and found no sizable increase in optical depth. The narrower contribution here is a direct, multipole-resolved replay on the **later, simulation-derived histories** of Bansal et al., including the specific fiducial flash they found was below three of four foreground-dependent kSZ limits. The [new kSZ and forest analysis](https://arxiv.org/abs/2612.07860) gives a separate bound for a different family of histories.

This does not show that every early ionization history is excluded, rule out the first stars, or solve the DESI–CMB disagreement. No cosmological parameters other than the amplitude prescription were varied. We did not refit kSZ, foregrounds, lensing, galaxy data or the Lyα forest. The published curves came from vector geometry rather than the original simulation arrays.

## Reproduce

With Python 3.12, a C/C++ toolchain, Poppler, curl and unzip, install the pinned Python requirements in a virtual environment and run `bash replay.sh` from this directory. CLASS may need `CC=gcc CXX=g++` during pip installation on systems without clang. No external data, likelihood tables, third-party software or plotted graphics are redistributed. Analysis and code were prepared with AI assistance.
