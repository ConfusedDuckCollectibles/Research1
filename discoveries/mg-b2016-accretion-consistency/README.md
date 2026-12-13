# Checking the accretion estimates for MG B2016+112

**Result:** The two published analyses do not reproduce one another’s X-ray luminosities under their stated power-law model and lens magnifications. The discrepancy concerns how fast the black holes are feeding, not the evidence that there are two of them.

[Huyan et al., ApJL 1013 L8](https://doi.org/10.3847/2041-8213/aec41d) used X-rays as an independent check on their optical estimates of the Eddington ratio, which compares a black hole’s inferred luminosity to a mass-dependent reference luminosity. Their source 2 is the same active nucleus seen in lensed images A and B; source 1 appears in image C.

## The comparison that fails

[Schwartz et al., ApJ 1013 132](https://doi.org/10.3847/1538-4357/aeaed4) report a source-2 rest-frame 2–30 keV luminosity of **8.3 × 10⁴⁴ erg/s** after demagnification, with a best-fit intrinsic photon index Γ = 1.46 (Figure 2 discussion and Table 2). Huyan et al. report an unobscured rest-frame 2–10 keV luminosity of **4.3 × 10⁴³ erg/s** for that source, citing the Chandra spectrum (Section 4.2.2).

For a photon spectrum proportional to E⁻ᵞ, the energy integral over a band is proportional to the integral of E^(1−Γ). At Γ = 1.46, the 2–10 keV band contains **41.76%** of the model’s 2–30 keV power. Thus the quoted broad-band normalization implies **3.47 × 10⁴⁴ erg/s** in the narrow band if already unabsorbed, or a **lower bound** of that value if the broad-band luminosity still includes absorption. Removing attenuation cannot make the inferred unabsorbed normalization smaller for the same power law. This is **8.06 times** Huyan et al.’s quoted value. Even using Γ = 0.71 as a deliberately hard sensitivity test, the implied floor is 1.81 × 10⁴⁴ erg/s. No claim is made that Γ = 0.71 is a confidence limit on the absorbed fit.

There is a separate arithmetic check within Huyan et al.: their quoted source-2 narrow-band luminosity, bolometric correction of 30, and image A mass limit of 5.5 × 10⁶ solar masses give **1.86**, not **0.9**, upon direct substitution. The same calculation for B and C gives 1.63 and 0.50, in agreement with their rounded values. With the printed optical luminosities, magnifications, mass limits and UV correction, direct substitution gives 1.18, 1.27 and 0.0063 for A, B and C, rather than 0.47, 0.51 and 0.04. These are arithmetic replays holding the quoted inputs fixed, not revised physical estimates.

## What this does not show

No spectra were refitted. An unstated change in model, flux normalization, lens magnification, or convention could account for some of the mismatch; the stated inputs do not. The audit does not overturn the dual-nucleus identification, determine either black hole’s true mass, or establish which is accreting at the greater fraction of its Eddington limit. Mass lower limits alone do not identify that ordering. The underlying published work is peer reviewed; this AI-assisted note is not.

## Reproduce

Run `python3 check.py`. It compares an analytic power-law integral against independent numerical quadrature and then evaluates the two papers’ quoted inputs. The script uses only the Python standard library and a small transcription of published numbers. See also the authors’ [optical preprint](https://arxiv.org/html/2609.31826) and [X-ray preprint](https://arxiv.org/html/2609.38590) for accessible equations and tables.
