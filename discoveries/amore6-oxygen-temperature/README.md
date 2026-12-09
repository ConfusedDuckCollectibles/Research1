# AMORE6: checking the temperature behind the oxygen estimate

**Two published oxygen-line calibrations put the paper's two-noise-level test at about 21,300–21,500 K, not 32,500 K.** The latter temperature is the high end of the adopted Gaussian prior, not a direct temperature measurement. This check does not identify the stars in the galaxy or establish a replacement oxygen abundance.

## What was checked

[Morishita et al., arXiv:2611.27979v3](https://arxiv.org/html/2611.27979v3), Methods → Inference of Oxygen Abundance and Table 1, report no [O III] λ4364 detection. They adopt a temperature of 25,000 ± 2,500 K and relate its upper three-standard-deviation endpoint to an auroral flux equal to two-thirds of the tabulated upper limit. Table 1 gives λ4364 <3.1, λ4960 = 18.6 ±3.4, λ5008 = 55.3 ±10.1 and Hβ = 226 ±5, all in units of 10⁻²⁰ erg s⁻¹ cm⁻². The source uses vacuum wavelengths; the calibrations use air labels 4363, 4959 and 5007 for the same transitions.

| Assumed λ4364 flux | Nicholls analytic fit | Izotov equation at 100 cm⁻³ | Nicholls atomic grid interpolation |
|---|---:|---:|---:|
| 2.067 (two-thirds of 3.1) | 21,545 K | 21,312 K | 21,583 K |
| 3.100 (full listed limit) | 29,363 K | 28,639 K | 29,426 K |

Conversely 32,500 K requires λ4364 ≈3.44–3.61 on that scale with the central fluxes. The neutral comparison here is central tabulated fluxes and nominal levels, not a likelihood reconstruction. A 32,500 K prior endpoint is not ruled out at any quoted confidence by this test: line-flux uncertainty, atomic models and limits all matter. The specific mismatch is the identification with **two-thirds** of the tabulated limit. Changing the summed nebular-line denominator by ±18% gives about 19,300–24,800 K for the same two-thirds test. The prior might be motivated by separate physical models; the discrepancy calls for clarification of the reported comparison, not rejection of the prior by itself.

## Why it matters, and what it does not show

Using the same measured bright lines in the Izotov ionic-abundance relation and holding the preprint's +0.075 dex correction fixed, 25,000 K gives 0.222% of the solar oxygen abundance, close to the preprint value. At 20,000 K it gives 0.340%; at 15,000 K it gives 0.654%. The λ4364 upper limit alone has no lower-temperature leverage; cooler examples are sensitivities, not complete models fit to all lines. Other diagnostics and a physically motivated temperature range can still support very low oxygen. No statement here reclassifies AMORE6 or tests whether its hard radiation comes from metal-free stars.

## Replay

Run `python3 temperature.py` from this directory. Standard library only. The script uses the two published formulae and separately linearly interpolates neighbouring rows in the atomic grid, without needing raw or reduced JWST files. [Izotov et al. (2006), equations 1–3](https://arxiv.org/abs/astro-ph/0511644); [Nicholls, Kewley & Sutherland (2020), equation 4 and Tables 4 and 9](https://doi.org/10.1088/1538-3873/ab6818). The latter grid uses λ4363/λ5007; the analytic fit and Izotov method use λ4363/(λ4959+λ5007). All observational numbers come from the cited preprint. No raw pixel extraction or outside peer review was performed. Analysis and checker were prepared with AI assistance.
