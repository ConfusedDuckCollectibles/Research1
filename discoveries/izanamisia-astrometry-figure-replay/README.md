# Izanamisia's published plot flips the along-scan residual, not the black-hole result

**Result.** In the released vector figure for Gaia's isolated black-hole candidate Izanamisia, the right-hand sky track positions reproduce the **negative** of the along-scan residuals shown in the left panel. The discrepancy is in the reconstruction for illustration. Re-fitting the along-scan measurements from the **left** panel independently of the track marker positions gives about **5.40 solar masses**, close to the authors’ 5.44. This does not identify an error in the reported mass.

For this audit the inputs are the original plots from the [Kaczmarek et al. preprint source](https://arxiv.org/abs/2612.06217) and the celestial coordinates of Gaia DR4 source 4511290951726598656 from the [ARI Gaia archive](https://gaia.ari.uni-heidelberg.de/). The original ESA epoch files were not recovered for this audit. A separate [Gaia catalogue paper](https://arxiv.org/abs/2612.04044) reports the event as GaiaDR4-ULENS-0826.

## Vector check

Extract the marker centers in the paper's original Izanamisia PDF, mapping the axes from their printed ticks. There are 95 matched observations after removing the legend swatch. The right panel shows a model-dependent across-scan coordinate, but projecting each plotted marker onto its own error-bar direction removes the across-scan component. This operation determines the absolute along-scan coordinate without choosing a sign convention for the undirected error bar.

- The resulting absolute coordinates disagree with the left-panel observations by a median **0.592 milliarcseconds**, up to **3.461 mas**.
- They agree with the reflection \(|2 w_{\rm fit}-w_{\rm observed}|\) to **0.000362 mas** or better on every marker. The 95 plotted error-bar lengths in both panels also agree in the same drawing order (median fractional deviation from unity about \(3\times10^{-6}\)).
- The reflected coordinate and the measured coordinate have the same uncertainty. This is an inversion around the fitted curve, not a reversal of a coordinate axis.
- Substitution of the observed signed residual in the usual projection would move the right-panel marker to the opposite side of the fitted along-scan coordinate. Neither that fix nor the plotted positions affect the reported statistical fit. The authors state that their fit uses the left-panel along-scan coordinates rather than their two-dimensional illustration.

## Approximate independent refit

Take along-scan coordinates and uncertainties from the left panel and scan directions from the undirected right-panel error bars. Recover their signs using the verified reflection relation; do **not** use the reflected coordinates as observations. Separately recover the plotted G photometry and error lengths. Refit a dark point lens using the JPL DE432s Earth-center ephemeris as an approximation to the Gaia observer, linear least squares for source astrometry, angular Einstein radius and the photometric baseline, and a multistart nonlinear fit for lens trajectory, timescale and parallax. This is not a reanalysis of the original transits or a posterior computation. Figure rounding, epoch conversion, Gaia's offset from Earth and model details differ from the original analysis.

| Check | Result |
|---|---:|
| Approximate unrestricted mass | 5.396 solar masses |
| Angular Einstein radius | 4.779 mas |
| Microlensing parallax | 0.1088 |
| Fix mass at 3 solar masses, refit remaining parameters | \(\Delta\chi^2=22.17\) in this approximate model |
| Delete 2015, 2017, 2018 or 2019 separately | Best mass 5.12–5.62 solar masses |
| Delete 2016 (includes event peak) | Mass is not meaningfully constrained; parallax hits lower numerical bound |

These figures check that the visual discrepancy does not explain the result in the paper. They are not a new confidence interval or a new physical detection. An official epoch-based replay including the Gaia observer position and all original filter choices would be needed for a precision uncertainty estimate.

## Replay

1. Download the preprint source archive for 2612.06217 and extract only `figs/izanamisia_vis.pdf` into this directory, preserving its path.
2. Download [DE432s](https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de432s.bsp) as `de432s.bsp`.
3. With Python 3, NumPy, SciPy, PyMuPDF and jplephem, run:

```sh
python leverage.py figs/izanamisia_vis.pdf
python reconstruct-gold.py
python phot-extract.py
python fit-gold.py
```

No third-party figures or derived epoch arrays are redistributed. Independent AI-assisted audit, not externally peer reviewed.
