# Do the two bands agree on which black hole is feeding faster?

**Result.** For the highly lensed pair MG B2016+112, the published ultraviolet and X-ray inputs do **not** give the same ordering of accretion rates relative to the Eddington limit when both bands use the same lens-corrected virial masses. This is a reproducibility check of the reported accretion comparison, **not** a challenge to the evidence for two active nuclei or a measurement of either black hole’s true mass.

## Published inputs

We used Table 2 and Sections IV.2.1–IV.2.2 of [Huyan et al., ApJL 1013 L8](https://doi.org/10.3847/2041-8213/aec41d) ([arXiv v2](https://arxiv.org/html/2609.31826v2)). A and B are two lensed images of the same physical source; C is associated with the other source. We compare C with B and repeat the ultraviolet calculation for A. We adopt the article’s stated effective magnifications of 2, 2 and 350, not a new lens fit.

| Image | Broad C IV dispersion, km/s | Observed rest-frame 1350 Å luminosity, erg/s | Adopted magnification | Table 2 mass scale, solar masses |
| --- | ---: | ---: | ---: | ---: |
| A | 605 | 4.3e44 | 2 | 5.5e6 |
| B | 611 | 5.3e44 | 2 | 6.3e6 |
| C | 599 | 3.5e44 | 350 | 4.8e6 |

The MUSE article also estimates intrinsic, unobscured rest-frame 2–10 keV luminosities of 1.0e43 erg/s for C and 4.3e43 erg/s for the physical source imaged as A/B from the [Chandra spectra](https://arxiv.org/abs/2609.38590). We use those values directly, without de-lensing again or re-fitting the X-rays. Both bands give C a lower *luminosity*. The question here is whether it is also fainter **relative to its own Eddington limit**.

## Replaying the calculation

The paper’s adopted [C IV calibration](https://arxiv.org/abs/astro-ph/0601303) scales as linewidth squared times ultraviolet luminosity to the power 0.53. Evaluate it once on observed luminosity and once after dividing the luminosity by the adopted magnification. Subtracting 0.56 dex from the first result reproduces all three Table 2 mass numbers within 1%. The 0.56 dex is a calibration scatter, not a strict lower bound on physical mass. Dividing the continuum luminosity by 350 before applying the calibration to C changes its nominal virial mass by a factor of 22.3. This size of correction is specific to the assumed continuum magnification. Using a de-lensed continuum in virial masses is also the convention in [independent work on lensed quasars](https://academic.oup.com/mnras/article/458/1/2/2622514).

| Quantity | A | B | C |
| --- | ---: | ---: | ---: |
| Virial central value with observed luminosity, million solar masses | 20.02 | 22.81 | 17.59 |
| Virial central value with de-lensed luminosity, million solar masses | 13.86 | 15.80 | 0.789 |
| UV Eddington ratio using literal Table 2 masses | 1.182 | 1.272 | 0.00630 |
| UV Eddington ratio using de-lensed virial masses | 0.469 | 0.507 | 0.0383 |
| X-ray Eddington ratio using the same de-lensed virial masses | one A/B source | 0.648 (A/B anchored on B) | 3.02 |

These are arithmetic outputs, not posteriors or measured physical masses. The published UV values (~0.5, ~0.5, ~0.04) reproduce with the de-lensed **central** masses, but not with the literal lower values in Table 2. Conversely the published X-ray comparison for B and C (~1.6 vs ~0.5) reproduces with the **Table 2** masses. It does not reproduce with the denominator that recovers the reported UV result. Applying the same 0.56-dex downward shift to every de-lensed mass would multiply both bands’ ratios by the same factor and not change their ordering.

## A check independent of the absolute Eddington scale

Let r be the actual mass ratio C/B. With the listed luminosities and common bolometric correction within each band, the C/B Eddington-ratio comparisons are 0.003774/r in the UV and 0.23256/r in X-rays. Both bands imply a lower fraction for C only if r exceeds 0.23256. The de-lensed virial calculation gives r = 0.04994, between the two thresholds. It implies C/B = 0.0756 in the UV and 4.66 in X-rays. Equivalently, holding those masses and X-ray luminosities fixed, the X-ray bolometric correction for C would need to be below about 21.5% of the corresponding correction for A/B to make its inferred fraction lower.

A different true mass ratio, continuum magnification, spectral attenuation, broad-line interpretation, or unequal bolometric corrections can change the result. The data do **not** establish that C is truly more active or super-Eddington. They also do not independently establish that C is accreting at a lower Eddington fraction in both bands. The observed line ratios, X-ray absorption, lens reconstruction and projected separation are not retested here.

## Reproduce

Run `python3 check.py`. It uses only the standard library and the published aggregate numerical inputs above, recalculates the mass and ratio table, and checks the ranking independently by ratios. AI-assisted; not externally peer reviewed. No proprietary data or source figures are redistributed.
