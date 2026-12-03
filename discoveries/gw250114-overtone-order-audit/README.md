# How much does GW250114 distinguish its two fastest ringdown tones?

**Scope: reproducibility and model comparison, not a challenge to general relativity or a new detection.** We replayed the black-hole merger GW250114 using the conditioned Hanford and Livingston strain and noise covariance released with [Suzuki et al.](https://doi.org/10.1103/6x5z-q9ml). At the start time highlighted in that paper, the data strongly favor adding an overtone to the dominant ring. They distinguish much less strongly between the first and second overtones when both are allowed as alternatives.

## What the same data say when we change the comparison

Here 220 is the dominant tone, 221 is the first overtone, and 222 is the second overtone. We fixed the remnant mass and spin to the published whole-signal reference values (68.1 solar masses in the detector frame, spin 0.68). We used the paper's 0.6-second data segments starting six remnant mass-time units after the peak, about 2.02 milliseconds. The entries below are improvements in twice the maximized log likelihood, so larger favors the model with the added tone. These are not detection probabilities.

| Tone added | Tones already allowed | Hanford | Livingston | Network |
| --- | --- | ---: | ---: | ---: |
| First overtone (221) | 220 | 39.87 | 28.85 | 68.72 |
| Second overtone (222) | 220 | 39.19 | 26.92 | 66.11 |
| First overtone (221) | 220 and 222 | 2.28 | 2.37 | 4.66 |
| Second overtone (222) | 220 and 221 | 1.60 | 0.44 | 2.05 |

The fundamental-plus-first model fits better than fundamental-plus-second, but its likelihood advantage is only **2.61** in twice-log units at fixed mass and spin. After removing the fundamental, the two candidate overtone subspaces have canonical correlations of about **0.986 and 0.961** in each detector. That is why each can explain much of the same feature. The separate fits are equivalent to the joint four-amplitude-per-mode waveform span, because for two independent detector responses two polarization coefficients per sine or cosine can represent arbitrary pairs of detector coefficients.

Over a broad mass and spin grid (40–100 solar masses, spin about 0–0.99), the maximized advantage at the same start drops to **2.30**. For these **equal-dimensional** two-tone models, using the same prior convention in each, the integrated first-to-second model ratio is about **2.2:1** for the paper-style uniform radial amplitude, or **3.6:1** for an isotropic Gaussian prior in noise-normalized waveform space (component scale 8). The Gaussian-centered mass/spin sensitivity yields about **4.7:1** or **6.1:1** under those choices, respectively. This weighting is based on the same event, not independent confirmation. These are illustrative conditional comparisons, not general odds that a physical tone exists. The paper-style equal-dimensional ratio uses the common broad radial-prior normalization, which would not cancel between models of different dimensions.

## Why the ordering matters

The published 99.9% result concerns an **orthonormalized amplitude under a specified ordering**, not an ordering-free test against every other overtone model. The authors explicitly discuss the hierarchy in Appendix A and show the possible ambiguity with a simulated 220+222 signal. Here we test that alternative using the released **observed** strain.

Putting 221 first in the orthogonalization after 220 gives it credit for any part of the signal projected onto that four-dimensional block, including signal that 222 could also fit. Putting it last tests only what it adds after both 220 and 222 are already allowed. The full three-mode waveform fit stays identical in either order. The supplied posterior diagnostic also integrates the paper-style radial profile in each order, without the study's kernel-density estimator. Reversing the order changes the effective amplitude prior as well, so the likelihood comparisons above are the main result.

The numerical gain for 221 conditional on 222 is larger at some earlier start times; the supplied 21-window table preserves that rather than generalizing from one selected start. These overlapping windows are not independent trials. This analysis does not show that 222 exists in isolation, negate other evidence for 221, or test whether either tone's frequency departs from general relativity.

## Reproduce

Run `bash replay.sh` with Python, NumPy, SciPy, h5py (or a compatible system HDF5 shared library), and curl. The fetch step makes validated HTTP byte-range requests against the [authors' public data release](https://zenodo.org/records/19939742), uses its ZIP directory, and checks the archive CRCs. It downloads only the needed files rather than the full 10.6 GB archive. The computation uses normal equations with a truncated negligible waveform tail, cross-checked against full-duration Cholesky-whitened direct least squares at four starts. The measured strain and frequency tables are not redistributed.

- [Suzuki et al., paper and Appendix A](https://arxiv.org/html/2605.03576v2), Secs. II–III, Fig. 2 and Appendix A.
- [Morisaki et al., orthonormal-mode likelihood](https://arxiv.org/html/2507.12376v2).
- [Motohashi’s Kerr mode frequency tables](https://zenodo.org/records/14380191).
- [Gravitational Wave Open Science Center event and data](https://gwosc.org/eventapi/html/O4_Discovery_Papers/GW250114_082203/v1/). This work uses public GWOSC-derived observations and the published analysis inputs; neither this audit nor its conclusions are endorsed by the LIGO, Virgo or KAGRA collaborations.
