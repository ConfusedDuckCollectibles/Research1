# How much reionization can the Planck polarization compression hide?

A high electron-scattering optical depth, around **0.09**, has been proposed as one way to ease a mismatch between the cosmic microwave background and measurements from the Dark Energy Spectroscopic Instrument. A burst of early ionization might slip past some tests based on how ionized bubbles are distributed. Can it also fit the large-angle polarization data if we do not even require the burst to have a particular shape?

**Not well in this Planck 2018 Gaussian likelihood replay.** At fixed background cosmology, allow any bounded electron history from redshift 6 to 30, including abrupt flashes, repeated bursts and recombination. At optical depth 0.09, the smallest five-mode Gaussian misfit is bracketed numerically between **16.76957 and 16.76977**. A feasible history near 0.062 has misfit below 0.024. Even the best high-depth history in this enlarged set therefore costs at least **16.7 in twice the log-likelihood difference** relative to an available lower-depth model.

| Direct optical depth | Continuous lower misfit | Feasible upper misfit |
|---:|---:|---:|
| 0.075 | 3.510 | 3.512 |
| 0.087 | 13.317 | 13.319 |
| 0.090 | 16.769 | 16.770 |
| 0.096 | 24.878 | 24.879 |

Bounds in the table are rounded outward. The favorable high-depth histories used for the upper bounds can contain sharply separated intervals of complete ionization. They are mathematical test profiles, not simulations of real galaxies. Constraining the history to be more realistic cannot lower the minimum within this same likelihood and redshift domain.

## What is and is not tested

This is a shape-relaxed calculation using the public [RELIKE Planck 2018 five-mode Gaussian compression](https://arxiv.org/abs/2104.13998), not a new analysis of the Planck maps, a confidence level or a full cosmological fit. It assumes a conventional ionized low-redshift baseline, singly ionized helium with hydrogen in the tested interval, fixed cosmology and no additional reionization beyond redshift 30. It uses the compression's admitted modes even for extreme histories; the adequacy of this compression for discontinuities is separate from optimizing it. It neither tests later Planck releases nor combines data with DESI. The result does not rule out all explanations of the cosmological tensions.

[Thornton et al.](https://arxiv.org/abs/2612.07860) constrain high optical depth with different observations, under a family of galaxy-driven reionization models. [Aggarwal et al.](https://arxiv.org/abs/2606.19459) and [transient reionization follow-up](https://arxiv.org/abs/2611.16005) explain why a flash can weaken constraints from some bubble-sensitive measurements. [Upadhyay et al.](https://arxiv.org/abs/2609.24989v2) already find that fitting specific flash models to Planck does not materially raise the inferred optical depth. The new step here is the continuous envelope over bounded profiles for the released Gaussian approximation, not a claim that the Planck tension itself is new.

## How the calculation works

Write the five projections as m = ∫ b(z)[x(z) − x_fid(z)] dz, with b equal to the tabulated modes divided by the redshift span. The released objective is F = (m − μ)ᵀ C⁻¹(m − μ). Independently of this compression, integrate the Thomson kernel k to compute the physical optical depth τ = τ_low + ∫ k(z)x(z) dz. This avoids substituting the projected optical depth for the direct optical depth in the constraint.

For any five-vector q and multiplier λ, the quadratic objective is at least 2qᵀ(m − μ) − qᵀCq. Subtract λk(z) from 2qᵀb(z) under the integral and add λ(τ − τ_low) outside. For every 0 ≤ x(z) ≤ x_max, the residual integral is bounded below by x_max times the integral of the negative part of 2qᵀb(z) − λk(z), retaining its sign. This inequality applies to the whole redshift interval, not only to sampled nodes. Positive λ also provides the same lower bound for any directly integrated optical depth at or above the target. The numerical bound is evaluated by quadrature with room left for rounding in the stated 16.7 result.

The fast search proposes dual parameters; a separate routine certifies where the residual crosses zero on each linear PC interval using concavity of the physical kernel. It constructs feasible profiles with the target optical depth and independently checks their misfits. A distinct spline optimization supplies an additional check and the low-depth reference.

## Reproduce

From this directory with Python, NumPy and SciPy:

```sh
curl -fsSL https://codeload.github.com/chenheinrich/RELIKE/tar.gz/d882adcaaa5a0b1947050854481f873134d42abd -o relike.tgz
mkdir -p RELIKE-master
tar -xzf relike.tgz --strip-components=1 -C RELIKE-master
OPENBLAS_NUM_THREADS=1 python profile.py
OPENBLAS_NUM_THREADS=1 python continuum.py
OPENBLAS_NUM_THREADS=1 python direct_dual.py | tee direct-dual.log
OPENBLAS_NUM_THREADS=1 python primal.py
```

[Sample outputs and input hashes](replay.txt) are included. Original source tables are fetched from the authors rather than redistributed. This note has not been externally reviewed.
