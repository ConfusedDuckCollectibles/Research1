# Does the energy budget close in these solar-core models?

**Four model outputs in a December 2026 solar-core study fall about 3.5–4.0% short of their own reported luminosities when checked against the standard steady-burning energy budget.** The gap appears in the four models that turn off plasma screening for part or all of the proton–proton chain. It does not mean the actual Sun is missing power. It means these published model outputs need a reconciliation before they can be used as evidence about the Sun's composition or the effects of removing screening.

## What we checked

When hydrogen fuses into helium, the same reactions generate heat and produce neutrinos. Weighting each type of neutrino by its associated heat gives an independent accounting check on a model's light output. [Vescovi et al., Eq. (23)](https://arxiv.org/html/2009.05676) give the identity and the corrections when intermediate nuclei accumulate or the star's structure evolves. The [December study, arXiv:2612.05247v1](https://arxiv.org/abs/2612.05247v1), describes a static core model, derives luminosity from nuclear energy generation in Eq. (7), and reports fluxes for the models evaluated at the same marginal-median parameter sets as its Table 2 luminosities. A marginal-median parameter vector need not fit the observations perfectly. That does not explain why two outputs of the *same* vector differ in the energy-budget check.

Using Table 1 of [Gonzalez-Garcia et al.](https://arxiv.org/html/2311.16226v2) for the heat coefficients, we gave the budget the most favorable possible split of the plotted total CNO flux among its three constituents. We also included two unplotted components, allowing pep neutrinos to be as numerous as **0.4%** of pp neutrinos (typical: about **0.24%**, from the same paper's Eq. (8)), and allowing **100,000 hep neutrinos/cm²/s**, above even that study's reported 99% upper ranges. These are deliberately generous solar-model allowances, not universal laws.

| December model | Reported light power | Upper steady-burning power from plotted fluxes | Shortfall |
|---|---:|---:|---:|
| ppI screening off, helioseismic coordinates | 3.8283 | 3.6767 | 3.96% |
| ppI–III screening off, helioseismic coordinates | 3.8353 | 3.6847 | 3.93% |
| ppI screening off, MB22 coordinates | 3.8148 | 3.6831 | 3.45% |
| ppI–III screening off, MB22 coordinates | 3.8305 | 3.6927 | 3.60% |

Powers are in 10³³ erg/s. The first model is specifically described as reproducing the observed luminosity within its uncertainty. Its plotted fluxes alone would require a pep/pp ratio of at least **5.35%** if pep were to make up the gap. As a control, two luminosity-calibrated screening-off models from [the same group's earlier evolutionary study, Fig. 4](https://arxiv.org/abs/2605.20366v1) give 3.8338 and 3.8336 on the same conventional accounting with typical minor fluxes, within 0.16% of their common 3.828 calibration. The earlier models remove screening from more reactions and are an accounting control, not a reproduction of the December fits.

For scale, standard-solar-model estimates in Vescovi et al. Table 3 total about 0.14–0.15% for the helium-3, nitrogen-14 and gravothermal corrections, with the **opposite** sign to what is needed here. A modified core model could have different corrections, so those estimates are **not** a mathematical bound on the new models. In the [released B23 radial models](https://doi.org/10.5281/zenodo.10174172), about 0.33% of pp neutrinos and 0.14% of model light power originate outside 0.3 solar radii, the December model boundary. That is a scale check, not an exact aperture correction for the December models.

## What would settle it

Publish the eight individual fluxes, the integrated nuclear heat with the corresponding screening flags, the radial limits for both calculations, and any intermediate-isotope or nonstationary correction for the same parameter vectors. A reporting mismatch, differing model routines, or a large unreported model-specific correction could explain the result. The public figures do not distinguish those causes. We did not rerun the stellar-evolution code or obtain a revised metallicity estimate. This is not a result about whether plasma screening exists in the Sun.

## Reproduce

Run `python audit.py` with Python 3, NumPy, Pillow and Poppler (`pdftocairo` and `pdftoppm`). It downloads two pinned arXiv PDFs and checks their hashes; local input options are available via `--help`. The December flux values come from vector paths in Fig. 4 and Appendix Fig. A.3. Overlapping cases agree across the figures. A separate pixel-based extraction and a published dimensionless luminosity normalization independently recover roughly 4% in the two Fig. 4 cases. The raster check was tested with Poppler 25.03; exact-color pixels can vary with rasterizer builds. No figures or model data are redistributed here.

Original AI-assisted reproducibility audit for Research1, not independently referee-reviewed.
