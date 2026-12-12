# Cosmicflows-4: a sphere average is not the velocity on its edge

A recent preprint uses galaxy motions to ask whether nearby structure can make dark energy look as if it changes over time. Its methods describe fitting **non-overlapping shells**. The 14 points in its velocity plot are instead substantially closer to the **enclosed sphere averages** that can be recovered from its cited Cosmicflows-4 figure. That distinction matters: a sphere average of either published fit predicts about **900 km/s** at 160 Mpc/h, compared with the point plotted there at **1,252 ± 28 km/s**.

This is a reproducibility and measurement-window audit. It does **not** establish what input file the authors used, refute the local-flow explanation, or measure dark energy.

**Follow-up:** [Supernova distance test](supernova.md). Neither fixed central flow improves the Pantheon+ Hubble diagram; the DES-Dovekie cross-check is more constraining for the Bézier curve than for the Gaussian-process curve.

## What the figures show

- [Luongo and Muccino, preprint v1](https://arxiv.org/html/2612.15859v1#S2.SS3): section II.3 describes non-overlapping shells. Equation 15 predicts the speed at one radius from the mass enclosed within it. Appendix A describes extrapolating six source curves from H₀ = 74.6–76.6 to 67.36.
- [Duangchan et al., cited Cosmicflows-4 source, v3](https://arxiv.org/html/2507.22236v3#S3.SS3): equation 11 describes forming **enclosed sphere averages** by volume-weighting shell velocities; its Figure 7 plots those sphere averages. To recover approximate shell speeds from those curves, we difference successive sphere moment sums, then divide by the shell volume. This is a reconstruction from plotted central values, not access to the original posterior chains.
- The 14 downstream x-coordinates coincide, to within 0.00011 in redshift, with source radii 40 to 300 Mpc/h mapped through Appendix A. Independently applying the printed H₀ extrapolation to the six source paths yields an RMS difference of **115–116 km/s** from the downstream plotted central values if they are sphere averages. Undoing the sphere average gives **302–332 km/s** for the shell interpretation, across both versions of Figure 7 and either adjacent-shell indexing convention. The sphere match is not exact and does not prove the input provenance.

## A like-for-like check of the published curves

Let `A = a H f D` at the common epoch and `δ₀(s)` denote the present-epoch radial density contrast. Equation 15 predicts the local monopole `v(R) = -A/R² ∫₀ᴿ s² δ₀(s) ds`. The volume average of **that velocity** is a different integral:

```text
<V>(R) = 3/R³ ∫₀ᴿ r² v(r) dr
       = -3 A/R³ ∫₀ᴿ s² (R-s) δ₀(s) ds .
```

For example, a regular linear flow `v(r)=kr` gives `<V>(R)=¾v(R)` exactly. This is separate from averaging the **density** in equation 15. If the actual observations are from a finite shell, the corresponding average is instead the volume-weighted velocity over that shell only.

| At 160 Mpc/h | Gaussian process | Bézier fit |
| --- | ---: | ---: |
| Published point-speed curve | 1,243 km/s | 1,241 km/s |
| Same curve averaged over the last 20 Mpc/h | 1,163 km/s | 1,164 km/s |
| Same curve averaged inside the sphere | 901 km/s | 904 km/s |
| Plotted input and quoted error | 1,252 ± 28 km/s | 1,252 ± 28 km/s |

An independent calculation converts the published **density** curves directly to sphere averages using the second integral. It agrees with averaging the published **velocity** curves to within 1 km/s at all 14 points. Keeping the curves fixed, the diagonal sum of squared residuals in the figure's quoted error units increases from **15–18** for point speeds to **747–749** for enclosed averages. This is a descriptive mismatch, **not** a significance calculation: sphere averages share data, and their covariance and exact estimator response were not available.

A small refit of the digitized points, using the same kernel family and the **seven plotted chronometer bins** rather than the 34 original points, can recover much of the velocity fit. With the paper's fixed GP hyperparameters, the nearby peak of the expansion residual rises from **5.51 to 7.27 km/s/Mpc** and the diagonal residual sum for the K-band data rises from **30.65 to 53.78**. Retuning the kernel gives **5.51 versus 7.41**; adding a 100 km/s velocity error floor reduces the peak difference to **5.48 versus 6.62**. The apparent phantom excursion survives these approximate refits. Neither the numerical changes nor their uncertainty should be treated as a new cosmology fit; a full analysis needs the exact velocity inputs, their window and covariance, and the full chronometer data.

## Reproduce

Python 3 with NumPy, SciPy and PyMuPDF. Download the two published PDFs; no publisher figures or PDFs are redistributed here.

```sh
curl -fL https://arxiv.org/pdf/2612.15859v1 -o paper.pdf
curl -fL https://arxiv.org/pdf/2507.22236v3 -o cf.pdf
python compare.py
python window.py
python origins.py
python independent.py
OPENBLAS_NUM_THREADS=1 python pilot.py
```

PDF SHA-256: `paper.pdf` = `95ec18d19a65cbc00f1d1a1a7bcdefaa198f19d7f2d6cf85e1fb127a0c32503f`; `cf.pdf` = `7f82e7fae0818485e9aa98446026ab8326833c0f5f347b6ed552d48ee93d5ea6`. The scripts read PDF vector paths and use printed axes for unit conversion. Extraction, simple radial windows, and the approximate refit do not reconstruct the original survey selection, nonlinear flow, or external datasets. Original research audit developed with AI assistance; independently checked numerically, not externally peer reviewed.
