# Gaia trajectory figures: reflected along-scan measurements

The 321 measured-position markers across all four right-hand trajectory panels in [Kaczmarek et al., arXiv:2612.06217v1](https://arxiv.org/html/2612.06217v1) are reflected along the scan direction about their corresponding fitted trajectory positions. The right-hand panels are useful for scan directions, but digitizing their marker positions as literal measurements reverses the along-scan residuals. Use the left-hand astrometry panels instead.

Let **u** be the signed unit scanning direction, **q** the position of the right-hand marker expressed in the axes' physical units, and **m** the fitted position at its epoch. The left-hand data and median model give along-scan positions `w_obs` and `w_model`. The measured-marker construction would give `u · (q − m) = w_obs − w_model`; instead, the plotted construction gives `u · (q − m) = w_model − w_obs`. The across-scan coordinate remains model-derived, not measured. To draw the measured along-scan residual with that same across-scan assumption, shift the right-hand marker by `2 (w_obs − w_model) u`.

| Panel | Markers | Fitted data coefficient | Fitted model coefficient | Direct RMS | Reflected RMS |
| --- | ---: | ---: | ---: | ---: | ---: |
| Fig. 2a, Izanamisia | 95 | −0.999929 | 1.999927 | 2.87998 | 0.000555 |
| Fig. 2b, Acherysia | 56 | −1.000022 | 2.000021 | 3.35735 | 0.000275 |
| Fig. 5a | 80 | −0.999992 | 1.999993 | 2.28727 | 0.000111 |
| Fig. 5b | 90 | −1.000024 | 2.000022 | 3.34065 | 0.000281 |

RMS values are in left-panel PDF points. The expected data and model coefficients are (+1, 0) for literal observations and (−1, +2) for the reflection. The verifier extracts the exact vector paths from the pinned PDF, pairs the left-panel observations and model by matching time positions and the right panel observations by plotted path order, and calibrates both right-hand axis scales from the equality of the left and right uncertainty-bar lengths. It fits a constant plus two projected coordinate-origin offsets; the coefficient comparison and both RMS comparisons use the same nuisance freedom. For Fig. 2a, an additional check using printed axis ticks rather than the fitted error-bar scale yields a maximum departure from the reflection of 0.00041 milliarcseconds.

## Replay

```sh
python -m pip install numpy pymupdf
curl -fL https://arxiv.org/pdf/2612.06217v1 -o paper-v1.pdf
python verify_2d_markers.py paper-v1.pdf
```

The check does **not** establish a mistake in Gaia's observations or the paper's astrometric fit: the authors fit the one-dimensional observations and describe the right-hand panels as a visualization. Our independent mass replay uses the left-hand along-scan marker positions, not the right-hand offsets.
