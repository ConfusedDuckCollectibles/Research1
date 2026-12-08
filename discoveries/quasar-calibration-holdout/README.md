# Quasar calibration: a reporting mismatch and a high-redshift validation

**Independent analysis, not externally peer reviewed.** [Favale et al. v1](https://arxiv.org/abs/2612.07714) report that letting a quasar's UV–X-ray relation evolve with redshift makes the full L20 catalog fit a conventional expansion history better. We tested that result on the high-redshift quasars not used for calibration, and checked whether a reader can reproduce the paper's numerical calibration from its tables and figure.

## The evolution correction helps out of sample

We fitted the flux-space relations to the [public Lusso et al. catalog](https://vizier.cds.unistra.fr/viz-bin/VizieR-3?-source=J%2FA%2BA%2F642%2FA150) at z ≤ 1.965, fixing the reference flat cosmology to H₀ = 70 and Ωₘ = 0.30. We then predicted X-ray fluxes at z > 1.965 **without fitting any of those X-ray measurements**. Prediction covariance propagates uncertainty in the common training coefficients. The split yields 1,892 training quasars in the public table (one more than the preprint reports) and 529 held out. The held-out result is similar when moving the split to 1.94 or 1.99.

| Comparison | Mean observed-minus-predicted log X-ray flux, standard | Same, evolving | Improvement in held-out −2 log predictive likelihood |
|---|---:|---:|---:|
| 529 high-redshift L20 quasars | +0.0938 | +0.0313 | 71.75 |
| 479 from catalog groups already seen in training, fitting group intercepts | +0.0869 | +0.0267 | 61.41 |

The mean offsets correspond to about 6.22 versus 1.73 model standard errors in the first comparison. Allowing each validation group an extra hypothetical 0.05-dex coherent calibration drift lowers that contrast to 2.46 versus 0.80 standard errors; the predictive likelihood still improves by 33.92. With group intercepts fitted on the training set and the same drift sensitivity the improvement is 23.49. These scores are not calibrated discovery significances, and the drift values are sensitivity scenarios, not measurements. Excluding z < 0.7 from training and varying the reference matter density do not reverse the improvement. Separate implementations use iteratively profiled weighted least squares and simultaneous likelihood optimization; both recover the same high-redshift pattern. This is a validation of the empirical correction in L20 **under a fixed reference cosmology**, not a demonstration of what causes the evolution, a fit of cosmological parameters, or a test on the reduced D24 subsample.

## Which printed calibration can be reused?

1. **Figure 3's series labels appear reversed in both samples.** Only the blue series has a fitted redshift coefficient α, but the legends label blue “standard.” The blue slope posterior peaks at 0.592 (L20) and 0.602 (D24); orange peaks at 0.648 and 0.641. This matches the *evolving* and *standard* uncorrelated rows of Tables 4 and 1, respectively, not the legend. Numerical peaks read directly from the author's vector source plots agree with independent Poppler renders.
2. **The L20 correlated evolving row in Table 4 does not replay with the reported flux equation.** Using both printed rows at the same distances, the correlated evolving row predicts a median 0.601 dex less X-ray flux than the uncorrelated evolving row, across 1,892 calibration quasars. With the paper's flux equation inverted, the median distance ratio is **0.189**. The ratio does not depend on the reference cosmology used for the flux test. For independent flat distance anchors spanning H₀ = 67.4–73 and Ωₘ = 0.25–0.40 (the tested combinations), re-centering only the intercept at the quoted correlated slope and evolution coefficient requires β = **8.56–8.59**, versus 7.98 in print. Other L20 rows reproduced their printed intercepts to within 0.025 dex under these proxy anchors. This is a conditional intercept check, not an estimate from the original Gaussian-process likelihood or a proposed corrected table entry.

The figure discrepancy and the problematic printed row do **not** establish which coefficients the authors actually ran, change the D24 residual significance, or establish any new conclusion about dark energy. The independent held-out flux test supports the direction of the main L20 claim despite those reporting issues.

## Replay

Run **bash replay.sh** with Python, NumPy, SciPy, Pillow, PyMuPDF and Poppler. The code downloads the author source figures and public catalog, checks versioned inputs, and performs the numerical comparisons. No third-party figures or catalogs are redistributed. AI assisted with the analysis and code.
