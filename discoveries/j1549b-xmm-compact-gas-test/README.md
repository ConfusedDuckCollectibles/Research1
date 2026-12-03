# Archival X-rays test the compact hot-gas interpretation of J1549B

The [millimeter study of the dual quasar J1549+1245](https://doi.org/10.1038/s41550-026-03025-y) reported a signal consistent with about 9.7 × 10⁶⁰ erg of hot gas in the direction of J1549B. It measures pressure along the line of sight, not the gas's depth. We used an independent XMM-Newton observation to test one concrete interpretation: a compact sphere of relatively cool gas supplying that signal.

**A weakly absorbed, 0.7–2 keV sphere of radius no more than 12 kpc would be too bright in X-rays to supply the entire signal under the response assumptions below.** This rules out a model, not the millimeter detection. Hotter gas, a much deeper distribution, or gas behind enough intervening material can evade the test. It does not, on its own, establish what heated the gas.

## What was measured and tested

- Observation **0763160201**: the three EPIC cameras recorded **764** total 0.5–2 keV counts in a 20 arcsecond aperture centered on the approximate J1549B position. The aperture includes both quasars, diffuse emission, and background. Without subtracting any of these, the one-sided 95% Poisson upper bound on the total mean is **811.1** counts. Independent FITS-coordinate calculations recovered the same integer count.
- We used 8.1 × 10⁶⁰ erg, the published central energy minus its quoted 1.6 × 10⁶⁰ erg uncertainty, as an explicit sensitivity setting. This is not a joint confidence interval. Holding the temperature and composition fixed, uniform gas minimizes thermal free-free emission for a given pressure integral and volume because emission is proportional to density squared.
- For a sphere of radius 12 kpc, we folded the thermal continuum through observation-specific pipeline effective areas and the referenced response matrices. We included Galactic absorption and used the lower exposure near the aperture, the lowest prediction among three MOS response variants for each MOS camera, and an additional factor of 0.5 relative to those extraction responses. That last factor is a conservative stress assumption, not a new point-spread calibration.
- Across the **entire** 0.7–2 keV interval, using bounds within each temperature cell rather than just testing grid points, the predicted mean is at least **1,559** counts with Galactic absorption only and **1,142** if the full source-frame screen is at most 10²² cm⁻². At 2 × 10²² cm⁻² the corresponding lower envelope is **860**, close enough to the count limit that the result is more vulnerable to modeling assumptions. Under the first two assumptions the same calculation limits this model component to about **5.8 × 10⁶⁰** and **6.8 × 10⁶⁰** erg, respectively, rather than the nominal 9.7 × 10⁶⁰ erg. These are conditional model bounds.
- An escape example: at 0.7 keV, a screen of 4.9 × 10²² cm⁻² puts the model below the aperture limit for the 0.5 retention setting. That column was reported for the unresolved quasar X-ray spectrum, not measured over this hypothetical bubble. A long line-of-sight volume also lowers X-ray emission at the same pressure. The continuum calculation omits metal-line emission and does not fit the overlapping quasars or constrain arbitrary temperature mixtures.

## Provenance and replay

- Primary millimeter result: [Hall et al., Nature Astronomy](https://doi.org/10.1038/s41550-026-03025-y) and [full author version, Figure 5 and equations 2–4](https://arxiv.org/pdf/2611.23487).
- Public [XMM pipeline products](https://heasarc.gsfc.nasa.gov/FTP/xmm/data/rev0/0763160201/PPS/), [calibration files](https://heasarc.gsfc.nasa.gov/docs/xmm/xmmhp_caldb_mirror.html), and [ESA encircled-energy guidance](https://xmm-tools.cosmos.esa.int/external/sas/current/doc/eupper/node4.html). Products and calibration data are retrieved on replay, not copied into this repository.
- Galactic column 3.47 × 10²⁰ cm⁻² and quasar comparison column: [Martocchia et al., Tables 1–2](https://www.aanda.org/articles/aa/pdf/2017/12/aa31314-17.pdf). Cold-screen cross sections: [Morrison & McCammon, Table 1](https://articles.adsabs.harvard.edu/pdf/1983ApJ...270..119M). Thermal Gaunt factors: [van Hoof et al.](https://doi.org/10.1093/mnras/stu1438). The code also compares a separate Born approximation.
- Cross-checks: the raw aperture count was recovered with Astropy and an independent manual tangent-plane calculation; dense and sparse detector-response folds agreed for the three central response matrices. The spectral and geometric interpretation remains model dependent. This analysis is AI-assisted and has not been externally peer reviewed.

```sh
sh fetch.sh
python -m pip install numpy scipy astropy
python calibrated.py
python crosscheck.py
```
