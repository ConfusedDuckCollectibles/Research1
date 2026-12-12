# When would weaker Atlantic circulation cool Europe below recent winters?

**Changing the temperature baseline changes the geographic answer, without changing the climate simulations.** In the archived low-emissions comparison from Alastrué de Asenjo and Schaumann, at a hypothetical 75% weakening of Atlantic overturning (AMOC), a majority of available model estimates put the average winter below the **1991–2020** baseline in **28 of 34** European country masks. Only **5 of 34** are below the **1850–1899** baseline by the same rule. For annual means, the contrast is **17 versus 4**.

Using only the three models with direct estimates of the cooling response in a warming climate and requiring all three to agree, the winter contrast is **29 versus 4**; the annual contrast is **18 versus 6**. So the difference is not supplied solely by the modeled sensitivities imputed for the rest of the ensemble.

| Emissions scenario, at 75% weakening | Annual: preindustrial → recent | Winter: preindustrial → recent |
| --- | ---: | ---: |
| SSP1-2.6 (low) | 4 → 17 | 5 → 28 |
| SSP2-4.5 (intermediate) | 1 → 3 | 2 → 5 |
| SSP3-7.0 (higher) | 0 → 1 | 0 → 2 |

In the low-emissions case the first open interval in which at least 18 country masks pass the majority-of-models test starts at **69.84% weakening** for winters relative to 1991–2020, and **77.68%** for annual means relative to the same baseline. The corresponding direct-estimate unanimity thresholds are **68.91%** and **72.07%**. For 1850–1899, neither criterion reaches 18 at any weakening from 0 to 100% in this linear calculation. The other two emissions cases do not reach 18 under either baseline. These are crossings *within the published linear calculation*, not estimates of tipping points. In particular the annual 77.68% crossing extrapolates slightly beyond the archived 75% endpoint.

### What this does and doesn't establish

The source paper explicitly shows both baselines. We add a matched count and coverage threshold for the same country masks across baselines, with a direct-estimate check. Its headline concerns cooling below **preindustrial** temperatures; this calculation does not contradict it. It shows why that headline is not equivalent to saying fewer locations could become cooler than the recent climate they're accustomed to. The contrast is strongest in the low-emissions scenario conditional on a severe circulation slowdown; we're not estimating how likely that combination is.

These are unweighted counts of 34 country masks from the source, excluding its Europe-wide aggregate, not fractions of land, population, model probability, or predictions of freezing. Models are neither independent nor equally credible; each available model contributes one conditional point estimate per mask. “Direct” is the source's three-model tier: MPI-ESM1.2-LR and CESM2 combined-forcing responses, and the GISS-E2-1-G response inferred from ensemble differences without a freshwater perturbation. Those sensitivities are applied to scenario projections; this is not a set of new simultaneous 75% weakening simulations. The result concerns 2091–2100 averages, not cold extremes or timing of circulation collapse. Responses can be nonlinear beyond simulated weakening, especially near collapse.

### Reproduce

The inputs are the authors' four cached per-model point-estimate sidecars in `cmip.nc` at [upstream v1.0.0](https://github.com/edualas/Temperatures_Europe_AMOC/tree/67bd4a4baa5ba23cd7fa00ae9ed1e2e56767772c), also distributed in their [Zenodo package](https://doi.org/10.5281/zenodo.23349132). We don't redistribute the NetCDF. The replay downloads the public 29 MB file, checks its recorded Git LFS SHA-256, and reads the named sidecars. With Python 3.11+ and the two dependencies in `requirements.txt`:

```sh
python -m pip install -r requirements.txt
bash replay.sh
```

We check every model-mask-scenario pairing (2,198 per season, including the aggregate) and verify that the baseline switch subtracts the same temperature offset at both 25% and 75%. Then we locate the exact rational zero crossings from the two archived endpoint values. Within each open interval the set of cold members is constant. A separate direct vector evaluation at the interval midpoints checks the crossing and all four reported fixed levels. Strictly below zero is counted as cooler; the earliest reported crossings are left bounds of open intervals, not claims about equality. This checks the regrouping of published estimates, not the authors' numerical climate simulations themselves.

Source: [Alastrué de Asenjo & Schaumann, Nature (2026)](https://doi.org/10.1038/s41586-026-11361-2), Fig. 3, Extended Data Figs. 4, 5 and 9, and equation (6). This follow-up was prepared with AI assistance and has not been externally peer reviewed.
