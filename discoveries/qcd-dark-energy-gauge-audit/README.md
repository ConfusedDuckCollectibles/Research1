# A coordinate-choice check for the QCD dark-energy calculation

**The published code predicts different sky and matter spectra when only the coordinate convention is changed.** At a representative parameter point from Lee et al. (2026), changing from synchronous to Newtonian gauge changes the temperature power at multipole 5 by about **−5.4%**, the lensing-potential power at multipole 50 by **+0.97%**, and today's linear matter power at 0.01 h/Mpc by **+2.13%**. The expansion history is identical in both runs. Two standard controls agree to much better than 0.02% for these three comparisons.

A gauge in this calculation is a convention for assigning spatial coordinates and time slices to the same perturbed universe. Observable power spectra should not depend on it. This is an implementation-level consistency result, **not** a new measurement, a refit, or evidence against a QCD contribution to the background expansion.

## Reproduce it

Run `python3 replay.py` with Git, Make, and a C/C++ compiler. It builds the authors' unmodified [public CLASS fork pinned to c572138](https://github.com/dlehdgk/class_qcd/tree/c572138a665530bf0f8d8871f66a51354f3303ce), runs both gauges, and writes the output tables and `summary.json`. Run `python3 conservation.py qcd-audit-build/standard/qcd_synchronous__background.dat` to reproduce the separate continuity-equation check. [Machine-readable spectrum results](spectra-check.json) and [continuity check](conservation-check.json) are included.

The QCD input uses the marginalized central values of the CMB-SPA + DES-Dovekie + DESI combination in [Lee et al., Table 3](https://arxiv.org/html/2606.20036v3#A1): H₀ = 67.74 km/s/Mpc, ωb = 0.022423, ωcdm = 0.11957, ln(10¹⁰As) = 3.049, ns = 0.9710, τ = 0.0552, and logistic switch parameters zq = 0.68, Δzq = 0.82. One massive 0.06 eV neutrino and N_ur = 2.0328 set the neutrino convention. These central values are **not** the joint best fit. The reference controls share the ordinary cosmology parameters; one uses a cosmological constant, another uses a time-variable fluid with the standard CLASS PPF perturbation closure (w₀ = −0.95, wₐ = −0.60). Each pair changes only CLASS's gauge input and output filename. The tighter rerun reduces the time and wavenumber steps and the perturbation integration tolerance. Temperature and lensing numbers come from the same unlensed-spectrum output in both the standard and tighter reruns; gravitational remapping was disabled in the tighter one to keep the replay small. Matter power is the default linear spectrum, not the gauge-specific underlying density transfer.

| Fractional change, Newtonian relative to synchronous | QCD, standard | QCD, tighter | ΛCDM, tighter | Variable fluid + PPF, tighter |
|---|---:|---:|---:|---:|
| CMB temperature power, ℓ = 5 | −5.399% | −5.409% | +0.016% | +0.016% |
| Lensing potential power, ℓ = 50 | +0.975% | +0.974% | +0.016% | +0.016% |
| Linear matter power, z = 0 and k = 0.01 h/Mpc | +2.129% | +2.129% | +0.008% | +0.008% |

The background tables in each pair match. The metric-potential average (φ + ψ)/2 is also about 1.06% higher in the QCD Newtonian run at z = 0, k = 0.01 h/Mpc. The table avoids near-zero transfer denominators and quotes the modest scale k = 0.01 h/Mpc rather than the largest relative discrepancies on super-horizon scales.

## Why this test fails

The new effective density and pressure enter [the background Friedmann implementation](https://github.com/dlehdgk/class_qcd/blob/c572138a665530bf0f8d8871f66a51354f3303ce/source/background.c#L576-L610). The code evolves the usual [linear Einstein equations in the two gauges](https://github.com/dlehdgk/class_qcd/blob/c572138a665530bf0f8d8871f66a51354f3303ce/source/perturbations.c#L6571-L6677) with the usual [species perturbation source sums](https://github.com/dlehdgk/class_qcd/blob/c572138a665530bf0f8d8871f66a51354f3303ce/source/perturbations.c#L6820-L7280), but adds no QCD effective density, momentum, pressure, or shear perturbation there. The paper explicitly treats the proposed contribution as a [background-only effect](https://arxiv.org/html/2606.20036v3#S2.SS3). This is distinct from saying there is no additional propagating scalar field. A model without a new propagating field can still have a metric-dependent stress response.

In the usual separately conserved effective-stress interpretation, the synchronous density equation for the added component contains

```text
δρ′ + 3 ℋ (δρ + δp) + (ρ + p)(θ + h′/2) = 0.
```

Primes are conformal-time derivatives, ℋ is the conformal expansion rate, θ is velocity divergence and h is the synchronous scalar metric trace. With all added stress perturbations absent, the remaining term is (ρ + p)h′/2. It vanishes for a cosmological constant, not generally for this evolving background. At z = 0 the published implementation gives effective w ≈ −0.9512. The omitted term's coefficient is 10.86% of the corresponding baryon-plus-cold-dark-matter metric-forcing coefficient at that redshift, or −4.10% near z = 1.5. These are relative coefficients of continuity-equation terms, not observational discrepancies. An independent finite-difference check recovered the background continuity equation in 1,961 table rows, with maximum absolute error in w of 2.2 × 10⁻⁷. Thus the background check and perturbation consistency problem are separate.

The generic difficulty with suppressing evolving dark-energy perturbations is known: see [Ma & Bertschinger (1995), Eqs. 29–30](https://arxiv.org/abs/astro-ph/9506072) and [Christopherson (2010)](https://doi.org/10.1103/PhysRevD.82.083515). The contribution here is a numerical test and reproducible measurement of that issue in this specific public QCD implementation.

## What remains open

- This does not determine how Lee et al.'s likelihood ratios, parameter constraints, or model rankings change. We did not refit CMB, lensing, BAO, or supernova data. The large-angular-scale temperature difference also should not be read as a detection significance.
- The tested implementation is the public fork linked by the paper. Exact chain configurations and a separate covariant response prescription were not established. Neither coordinate option has been identified as the corrected answer.
- The QCD background's distance predictions are not contradicted by this test. The next step is to supply a covariant linear metric/stress response or explicitly controlled approximation, test both gauges, then recompute the affected likelihoods.
