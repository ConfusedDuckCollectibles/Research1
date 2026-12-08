# Does reconstructed CMB lensing reject the proposed JWST matter-power boost?

**Reproducible companion measurement, not externally peer reviewed.** The released ACT, South Pole Telescope (SPT), and Planck lensing reconstructions do **not** independently reject the specific smooth matter-power enhancement proposed to fit the abundance of early bright galaxies. This tests a different observable from the temperature/polarization plus patchy-kSZ analysis; it does not rerun or refute that analysis. It does show that the distinction between the two observables matters.

## Matched comparison

[Mehta and Mukherjee's forecast and galaxy fit](https://arxiv.org/abs/2509.21952v3) use a phenomenological matter-power multiplier of 1 + b(z/100)(k/0.1 Mpc⁻¹)², with best-fit b = 1.15. Their [follow-up](https://arxiv.org/abs/2612.11182v1) finds b < 0.18 at 95% credibility on its Planck-based setup. It fits lensed two-point spectra and foreground templates, not the reconstruction bandpowers evaluated here.

We fix a Planck-like background (H₀ = 67.36, physical baryon and cold dark matter densities 0.02237 and 0.1200, Aₛ = 2.10×10⁻⁹, nₛ = 0.9649, τ = 0.0544 and summed neutrino mass 0.06 eV). CAMB supplies the nonlinear spectrum and the baseline convergence spectrum. We project the modified-to-baseline ratio with a flat Limber kernel and apply it to that baseline before binning. This is a direct modification to the nonlinear spectrum as written, not a simulation of the underlying physics. We use the released CMB-marginalized, Hartlap-adjusted lensing-only likelihood, including survey cross-covariances in joint runs. The `global` test applies the boost throughout the line of sight, with a numerical small-scale cutoff of 100 Mpc⁻¹; reducing it to 30 or 10 Mpc⁻¹ yields the same qualitative conclusion.

| Reconstruction likelihood | b = 1.15 minus b = 0, Δχ² | Δχ² with a separate free overall amplitude for each template | Fixed-background 95% upper limit on b |
|---|---:|---:|---:|
| ACT baseline | −0.060 | +0.256 | 4.316 |
| ACT extended | −2.374 | −1.924 | 3.167 |
| ACT + Planck extended | −2.190 | −1.929 | 3.134 |
| ACT + SPT extended | −2.415 | −0.855 | 1.337 |
| ACT + SPT + Planck extended | −2.185 | −1.325 | 1.351 |

Negative differences favor the fixed boosted template over the unboosted template on these data; they do not constitute evidence for a detection. For the three-survey test, the fixed-background best fit is b ≈ 0.715. The upper limits use a uniform prior 0 ≤ b ≤ 10, matching the follow-up's amplitude prior, and are not limits from a full cosmological fit. The overlapping rows must not be combined as independent evidence.

## What actually probes the early Universe?

Restrict the identical b = 1.15 enhancement to 6 ≤ z ≤ 20 and k ≥ 0.1 Mpc⁻¹. In the Limber approximation, L + 1/2 = kχ; at z = 6 the lower multipole boundary is L + 1/2 ≈ 842.48. None of the baseline ACT bin windows used here overlaps that support. The extended ACT, SPT and Planck combination does overlap it, but the predicted signal separation is only **0.45 covariance-weighted standard deviations** at fixed background, compared with **3.00** for the global model. This is a template-separation norm, not a detection significance. The localized model changes the joint χ² by −1.27 (−1.10 after profiling the overall amplitude). Much of the global model's response in these data comes from z < 6. The redshift/window cut is a diagnostic, **not** a claim that a dynamically self-consistent cosmology with that cut explains the bright-galaxy counts or evades other small-scale constraints.

## Replay and verification

Use Python 3.12, NumPy 2.5.5, SciPy 1.18.1 and CAMB 2.0.5, or comparable versions. Fetch rather than redistribute the official [NASA LAMBDA joint likelihood](https://lambda.gsfc.nasa.gov/product/act/actadv_act_spt_joint_prod_get.html) ([Qu et al.](https://arxiv.org/abs/2504.20038), [ACT map likelihood](https://arxiv.org/abs/2304.05203), [ACT bandpowers](https://arxiv.org/abs/2304.05202), [Planck reconstruction](https://arxiv.org/abs/2206.07773)); its code and input data are not included here.

```sh
python -m pip install numpy==2.5.5 scipy==1.18.1 camb==2.0.5
curl -fLO https://lambda.gsfc.nasa.gov/data/suborbital/act_spt_joint/spt_act_likelihood-1.0.tar.gz
echo 'c6948403fec7ff8c3a7d2ad17ea12ae53977623eaedf2369db6481256f014d56  spt_act_likelihood-1.0.tar.gz' | sha256sum -c
tar xzf spt_act_likelihood-1.0.tar.gz
export PYTHONPATH="${PYTHONPATH:+$PYTHONPATH:}spt_act_likelihood-1.0"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4
python project_density.py
python fit_reconstruction.py theoryhi4200.npz
python project_weyl.py
python fit_reconstruction.py theoryweyl.npz
```

The density calculation integrates in redshift. The independent projection uses CAMB's Weyl-potential transfer in comoving distance, with explicit integration limits for each window; the baseline uses the same cosmological parameters. For the three-survey result, the Weyl replay gives Δχ² = −2.183 and upper limit b = 1.351 (density: −2.185 and 1.351). The likelihood calculation is checked against both the official implementation and a whitened residual calculation. A separate run against the [ACT DR6 v1.2 release](https://lambda.gsfc.nasa.gov/product/act/actadv_dr6_lensing_lh_get.html) gives the same ACT-only and ACT+Planck results. Neither route fits high-ℓ temperature/polarization or kSZ. To adjudicate the stronger two-point bound, the next step is to replay that distinct fit with its full bandpower covariance, consistent calibration, and explicit model conventions, not to multiply these likelihood rows together.

AI-assisted analysis and code; no external review.
