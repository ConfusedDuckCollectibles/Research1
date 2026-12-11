# Which black hole in MG B2016+112 is feeding harder?

**Finding:** The two discovery papers support a close pair of active black holes. They do not yet provide a reproducible cross-check of which is feeding faster **relative to its mass**. The optical accretion ratios reproduce using lens-adjusted central mass proxies rather than the listed mass limits. Using that same mass convention in the X-ray comparison reverses the ranking if its quoted X-ray luminosities are taken literally. One of those luminosities also cannot be obtained by the stated band conversion from the companion paper's published normalization and power law.

This is a consistency check, not a new mass estimate or a challenge to the evidence for two active nuclei.

## 1. Three images, two sources, and two mass conventions

[Huyan et al., MUSE, §§4.2.1–4.2.2 and Table 2](https://doi.org/10.3847/2041-8213/aec41d) list images A and B of one source and C of the other. Their Equation 1 uses broad-line width squared and the 1350 Å continuum luminosity raised to 0.53. Applying it to the printed **observed** luminosities and subtracting the stated 0.56 dex scatter reproduces the table's nominal lower values (5.5, 6.3, 4.8 million solar masses). This arithmetic does not make them hard physical lower bounds: unknown extinction, magnification, and application of a type-I calibration to this obscured system remain relevant.

For the reported optical Eddington fractions, divide the optical luminosity by the adopted magnification in **both** the luminosity and central mass formulas, holding line width fixed. That gives 0.469, 0.507, and 0.038, matching the values in the paper. Inserting the table's lower values directly into the same luminosity calculation instead gives 1.182, 1.272, and 0.0063.

| Using the reported magnifications | A | B | C |
| --- | ---: | ---: | ---: |
| Lens-adjusted central mass proxy, millions of solar masses | 13.86 | 15.80 | 0.79 |
| UV Eddington fraction with those central mass proxies | 0.469 | 0.507 | 0.038 |
| X-ray Eddington fraction with the table masses and the MUSE paper's two quoted X-ray luminosities | 1.86 | 1.63 | 0.50 |
| X-ray Eddington fraction with the same mass convention as the UV row, keeping those quoted X-ray luminosities fixed | 0.74 | 0.65 | 3.02 |

The X-ray paper combines A and B as one spectrum for **source 2**, not two independent accretion measurements. The table here uses the quoted source-2 luminosity in both columns as alternative optical mass proxies for that same source. The stated X-ray values for B and C are reproduced using the table masses. A's stated 0.9 does not follow from the single quoted source-2 luminosity: it would require roughly half that luminosity or another adjustment. Using the shared mass convention makes C/B about 0.076 from UV and 4.66 from the quoted X-ray inputs. This comparison is expressly conditional; it does not establish a high actual accretion rate for C.

## 2. A check on the quoted X-ray input

[Schwartz et al., Chandra, Figure 2, §3, Table 2](https://doi.org/10.3847/1538-4357/aeaed4) give lens-corrected 2–30 keV luminosity **8.3×10⁴⁴ erg/s** for source 2 and photon index 1.46 in the fit with intrinsic absorption. The MUSE paper quotes an **unabsorbed** 2–10 keV luminosity of **4.3×10⁴³ erg/s** for that source, citing the Chandra fit.

In the published power-law model, the unabsorbed energy luminosity integrates as the integral of energy to the power 1 minus the photon index. At index 1.46, 2–10 keV contains **41.76%** of the unabsorbed 2–30 keV luminosity. Even if the published broad-band number still includes absorption, removing absorption can only increase it. At the same source and lens normalization, the narrow-band unabsorbed value must therefore be **at least 3.47×10⁴⁴ erg/s**, about **eight times** the quoted value. The lower bound remains a factor of 5.9 with the alternative slope 1.07 from the fit without intrinsic absorption, and a factor of four at slope 1.46 even if the broad-band normalization is halved. The exact value still requires the fitted normalization and a common definition of absorption and image accounting.

The ranking reversal in the table is therefore a demonstration of convention sensitivity, not a corrected X-ray ranking. A joint refit should propagate the mass-calibration scatter, obtain wavelength-specific magnifications, and document the X-ray band and image normalization. Both papers' evidence for a dual active nucleus is separate from these arithmetic checks.

## Reproduce

Run `python check.py` with Python 3 (standard library only). It reproduces the two optical mass conventions and checks the spectral-band calculation both analytically and by numerical integration. Inputs are the cited published tables and text; no raw telescope records or PDFs are redistributed. AI-assisted research audit, not externally peer reviewed.
