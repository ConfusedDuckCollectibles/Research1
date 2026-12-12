# What drives the ACT two-point penalty for the JWST matter-power boost?

**In the public ACT DR6 foreground-marginalized two-point spectra, temperature supplies most of the fit penalty for one proposed explanation of unusually bright early JWST galaxies.** At a fixed Planck-like background and fixed calibration, the global power-boost template worsens χ² by 27.93. The temperature–polarization cross-spectrum and polarization spectrum contribute only 2.15; the conditional temperature contribution is 25.79. A variant that keeps the same enhancement between redshifts 6 and 15 but turns it off elsewhere has a much smaller total penalty, 1.95. This is a different observable from [our earlier direct lensing-reconstruction test](../jwst-matter-boost-lensing-reconstruction/).

The [December preprint](https://arxiv.org/abs/2612.11182v1) used multifrequency temperature and polarization with simultaneous patchy-kSZ and foreground modeling. It reported a 95% upper limit of 0.18 on its matter-boost coefficient under Planck assumptions. We test which compressed two-point spectra distinguish the templates and how much that depends on temperature-residual freedom. We do **not** reproduce that paper's joint fit or report an alternative cosmological exclusion.

## Same data, different questions

Each number is the difference in fit statistic between the case with the [JWST-motivated](https://arxiv.org/abs/2509.21952v3) coefficient 1.15 and the case with zero. Positive values favor zero. We use ACT-lite band centers at or above 2175, through its last published center at 6125.5 (15 bins per spectrum). The native ACT bin windows are applied; the data stop short of the preprint's stated range through 7525.

| Model and fitting choice | Global boost | Boost only at 6 ≤ z ≤ 15, k ≥ 0.1 Mpc⁻¹ |
|---|---:|---:|
| Joint TT, TE, EE, full covariance, fixed calibration | +27.93 | +1.95 |
| TE and EE, full covariance, fixed calibration | +2.15 | +0.21 |
| Conditional TT given TE and EE, fixed calibration | +25.79 | +1.73 |
| Joint spectra with linked ACT calibrations profiled | +17.58 | +1.03 |
| Same, with signed TT residual and an illustrative Gaussian width of 1 μK² | +7.06 | +0.38 |
| Same, with width of 2 μK² | +2.47 | +0.10 |
| Same, signed TT residual free | −0.09 | −0.06 |

The TT residual uses the official unpolarized kSZ-like template shape, normalized at ℓ=3000. It is an **additional signed residual in already foreground-marginalized data**, not a physical negative kSZ amplitude, an ACT calibration measurement, or a replacement for fitting frequency-dependent foregrounds. The Gaussian widths are stress tests, not priors inferred from ACT. The free fit requires a signed residual of about −2.65 μK² at zero boost and −4.36 μK² at 1.15. Replacing the template with a constant in Dℓ gives a similar sensitivity in the separate free-per-spectrum-amplitude test. This exercise identifies a spectral degeneracy, not evidence that such a residual actually exists.

Using the ACT team's released P-ACT best-fit background parameters instead gives linked-calibration differences of +16.86 and +0.99, or −0.30 and −0.07 with the free signed residual. A diagnostic that discards all off-diagonal covariance, leaving independent per-spectrum amplitude profiling unchanged, makes the Planck-like global contrast **+44.01** rather than **+17.51**. The covariance and extra-residual tests answer different questions, and neither is an allegation that the preprint's implementation used those alternatives.

## Method and reproduction

1. Start with CAMB 2.0.5's standard lensing potential. Integrate the matter-bias increment in a flat-universe Weyl-potential calculation and then relens the same primary spectra with CAMB. The multiplier increment is `b * (z/100) * (k/0.1 Mpc^-1)^2`; the global comparison retains k≤30 Mpc⁻¹, and the finite-redshift case also has k≥0.1 Mpc⁻¹. The localized case is a sensitivity template, not a self-consistent alternative cosmology. The baseline unlensed spectra and background are held fixed. Zero-boost relensing reproduces native lensed spectra in the tested range to numerical precision.
2. Fit the released ACT-lite data with its full covariance. For fixed calibration, split χ² into the TE/EE marginal and the TT conditional terms using a Schur complement; their differences sum to the joint contrast. Whitened residuals and a separate direct covariance solve agree. For linked calibration, profile positive multiplicative scales `exp(a)`, `exp(a+b)`, and `exp(a+2b)` for TT, TE, and EE. These are equivalent to freely fitting two linked amplitude factors. In temperature-residual tests, add the Gaussian penalty on its signed coefficient where specified.
3. Reproduce with Python, NumPy, SciPy, CAMB 2.0.5, and sacc 2.4. The optional residual tests use the template file from fgspectra 1.1.0.

```sh
curl -fLO https://lambda.gsfc.nasa.gov/data/act/pspipe/sacc_files/dr6_data_cmbonly.tar.gz
echo '3f057c2569211ada03759530b74848b322edc3d68d66b6b8c2db0679547dbbd8  dr6_data_cmbonly.tar.gz' | sha256sum -c
tar xzf dr6_data_cmbonly.tar.gz
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1
python theory.py 5 4450 predictions_hi.npz
python fit.py predictions_hi.npz
python altmod.py
python theory_alt.py 2 2050 predictions_pact.npz
python fit.py predictions_pact.npz
KFILE=$(python -c 'import fgspectra,pathlib;print(pathlib.Path(fgspectra.__file__).parent/"data/cl_ksz_bat.dat")')
python independent.py predictions_hi.npz "$KFILE"
python constrained.py predictions_hi.npz "$KFILE"
python constrained.py predictions_pact.npz "$KFILE"
```

Primary sources: [ACT DR6 power-spectrum products](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/), [ACT-lite likelihood](https://github.com/ACTCollaboration/DR6-ACT-lite), [ACT/P-ACT best fits and foreground definitions](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_pspipe_best_fits_info.html), and [CAMB's relensing convention](https://camb.readthedocs.io/en/latest/results.html). A physical inference needs the explicit multifrequency likelihood with calibration/foreground priors and a consistent patchy-kSZ model; the residual test does not supply those.

AI-assisted research note, not externally peer reviewed.
