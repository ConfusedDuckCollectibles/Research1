# What the forest dark-energy fit does below its template cutoff

**Scope:** An independent check of the public [PRIYA–eBOSS preprint](https://arxiv.org/abs/2612.15935v1) and its [released code and inputs](https://github.com/garciaeh77/lya_emulator/tree/b98b655558998c3d4f12ea2a1fe79003709353ff). This is a reproducibility note, not a new dark-energy constraint. No chain result is reproduced.

## Three choices that are not equivalent

1. Section III describes a unit multiplier, i.e. no response to the dark-energy amplitude, below the template’s supported wavenumbers. The pinned public interpolator instead holds the response at the boundary as wavenumber decreases. In a direct test all four flagged eBOSS coordinates in each redshift block receive a nonzero response; the edge response ranges from +1.828% at redshift 2.6 to −2.133% at 4.0 at unit amplitude. The native-grid injection carries the clamp through rebinning in the companion replay. The [public history](https://github.com/garciaeh77/lya_emulator/commit/e5226b11722f67ef18044aa3df87fb000e0d369d) shows that the lower-edge behavior changed; the previous public implementation zeroed it. This does not identify the exact code run for any unreleased chain.
2. The released covariance scales rows and columns, not just individual variances. If low and retained coordinates have covariance blocks A, B, D, the retained part of the scaled *precision* is the inverse of D − BᵀA⁻¹B, independent of the boost factor. Removing the flagged points instead uses the inverse of D. The boosted objective approaches the retained conditional quadratic at fixed residual, not the retained marginal quadratic. At redshift 2.6 the ratio can reach 1.2844 along one retained residual direction; this is a worst-direction result, not a 28% change to the science signal. For the authors’ public data-vector test template (measured power times response), S/N is 4.2112 with the clamped boost, 4.2232 when zeroing the four observed coordinates with that covariance, and 4.1485 when dropping them. The unboosted clamped result is 4.5636. The second figure matches the archived public data-vector test; it is not the paper’s emulator-based Fisher number.
3. The public cluster fit turns on the h and feedback penalties. The code adds −((x−μ)/σ)² to a log likelihood whose data term has a factor of ½. The public code therefore implies Gaussian widths σ/√2 for those two penalties if the launcher settings apply, not the widths in Table II. This is a code-level comparison, not a claim about unseen runs.

## Why it matters

The paper compares the template amplitude with three supernova-motivated amplitudes and regards only the mildest as compatible at its reported upper limit. Template support matters at two distinct levels: zeroing a *native-grid* mode can also change the first *retained observed* mode if its interpolation pair straddles the boundary; zeroing only the observed low-k coordinates does not. A support test should specify which is intended and preferably include a hard data cut on a matched data vector.

The companion scripts reconstruct predictions from the public GPy JSON state and the corresponding bundled training spectra, evaluate the released eBOSS covariance, and adjust all 14 non-amplitude fit parameters in bounded numerical least squares. They compare only like-sized data vectors within each scenario. Common fixed-amplitude scores are differences from the minimum in each tested scenario, with the penalties as coded. These are numerical profile checks, **not** marginalized limits or calibrated significance. Full amplitudes 0.71 and 1 refer to the preprint's DES Y5 proxy and Union3 response. The diagnostic table below reports the sensitivity.

| Data treatment (redshifts 2.6–4.0) | Δ profile score at 0.71 | Δ profile score at 1.00 |
| --- | ---: | ---: |
| Boosted covariance, edge clamp | 2.91 | 4.48 |
| Boosted covariance, zero observed low-k response | 2.91 | 4.47 |
| Boosted covariance, zero on native grid | 5.02 | 7.45 |
| Drop low-k data, otherwise use the clamp | 2.45 | 3.79 |
| Standard covariance, edge clamp | 0.08 | 0.40 |
| Standard covariance, zero observed low-k response | 5.30 | 8.79 |
| Standard covariance, zero on native grid | 6.66 | 10.56 |

In this replay, changing the treatment of only the observed low-k response barely affects the boosted result but changes the standard-covariance result considerably. The standard-covariance comparison is relevant to footnote 4, which describes the unboosted result as largely unchanged while saying these points have no response. With the standard covariance and clamp the free fit reaches approximately 0.46; its score is only 0.25 below the zero-amplitude fit. This is not evidence for evolving dark energy. With a boost, zeroing before rebinning is materially different from zeroing after rebinning. Changing the penalty multiplier from 2 to 1 changes the boosted/clamped 1.00 score from about 4.48 to 4.44, much less than the support choices.

## Replay and limitations

Use Python with NumPy, SciPy and h5py. From this directory:

```sh
pin=b98b655558998c3d4f12ea2a1fe79003709353ff
mkdir -p /tmp/priya-audit
curl -fL "https://codeload.github.com/garciaeh77/lya_emulator/tar.gz/$pin" \
  | tar -xz -C /tmp/priya-audit --strip-components=1
here="$PWD"
cd /tmp/priya-audit
OPENBLAS_NUM_THREADS=1 python "$here/check.py"
OPENBLAS_NUM_THREADS=1 python "$here/profile.py" 2
```

Use penalty multiplier 1 to implement the literal Table II Gaussian widths. Add scenario strings such as `boost_clamp:4.0` to run only those cases. The covariance calculation is independently checked by Cholesky and direct solve, and by singular-value and generalized-eigenvalue identities. The historical GPy replay checks its stored normalized training outputs and its input mapping against the separately stored HDF5 training vectors before predicting. Numerical fits use two starts; interpolant boundary kinks can prevent exact convergence or leave close local minima, so treat the last displayed digit as approximate.

The public launcher expects an unsuffixed training HDF5 path, and the current fork's GP implementation looks for PyTorch states. The pinned archive contains the older GPy JSON and a differently named HDF5 file but does not contain the exact chain state and samples. Our GPy predictions do not reproduce the paper’s Table III totals exactly. Neither the numerical shifts here nor the code–text differences establish that the published 0.572 bound changes by a particular amount. A direct re-run of the original chain should release its exact state and compare matched redshift coverage, hard deletion, observed-coordinate zeroing, and treatment on the native grid. The audit does not test whether dark energy actually evolves.

Data and template credit: [Chabanier et al., eBOSS DR14](https://arxiv.org/abs/1812.03554), [Garza et al., hydrodynamical response](https://arxiv.org/abs/2601.00767), and the authors of the PRIYA–eBOSS release above. No third-party data or trained state are redistributed here. AI-assisted research, not peer reviewed.
