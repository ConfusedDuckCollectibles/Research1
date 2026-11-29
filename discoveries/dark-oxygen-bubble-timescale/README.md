# Can trapped air be ruled out by a subsecond diffusion calculation?

**Result:** The 15 rows of a published dark-oxygen table do not match the diffusion distances printed above them. The mismatch is reproducible from the paper's optics workbook and cannot be explained by rounding. Also, an oxygen concentration inside a gas bubble is not the oxygen concentration at the water side of its interface. Using the water-side concentration and making the transfer geometry explicit removes the subsecond argument as a general upper bound. **None of this establishes that trapped air was present or that the reported seafloor oxygen came from air.**

## 1. Check the published calculation before changing the physics

[Sweetman et al. (2024)](https://doi.org/10.1038/s41561-024-01480-8) report dissolved oxygen increases in submerged chambers. They argue against one source of contamination because oxygen from a trapped air bubble would enter water in less than a second. Extended Data Table 3 invokes Fick's first law at fixed initial contrast and bubble geometry. The column headings use 10 and 10,000 nm.

For transport over distance L at fixed area A, diffusivity D, and concentration difference ΔC, the initial **inventory-to-rate** time is `t = n L/(A D ΔC)`, where n is the amount of oxygen to transfer. Consequently, changing only L from 10 to 10,000 nm must multiply this quantity by 1,000. The printed times instead differ by 94.9–103.0×. All 15 thick times divided by 100 round to their printed thin times. The reported values are incompatible with a 1,000-fold ratio even allowing ±0.0005 seconds per printed cell. Twelve of 15 printed thick entries already exceed one second.

To check which column the numbers resemble, we calculate each inventory from the source-series maximum minus the initial reading, multiplied by the reported water volume; use the paper's Boyle-law approximation at the deployment depth; then use a spherical bubble's initial area and the gas-side partial oxygen concentration. The thin times back-calculate to effective distances of **9.67–10.50 nm** (rounding dominates). The thick times back-calculate to **996.1–996.9 nm**, not 10,000 nm. In this reconstruction the printed thick numbers are within 0.4% of the result for a 1,000 nm path. A literal 10,000 nm path gives **7.71–14.68 seconds** while retaining the gas-side contrast they describe. This does not establish whether the discrepancy is in a label, the numerical inputs, or some other implementation detail.

## 2. A correct phase boundary makes the timescale geometry-dependent

In a liquid diffusion calculation the relevant gradient is between oxygen dissolved at the water side of the interface and oxygen dissolved in the bulk water. Replacing that gradient with the bubble's gas-phase concentration is not a liquid-side boundary condition. We illustrate the difference with the [García–Gordon fit](https://doi.org/10.4319/lo.1992.37.6.1307) at 1.6 °C and salinity 35, an ideal partial pressure, and [Bittig et al.'s hydrostatic solubility correction](https://oceanrep.geomar.de/30690/1/bittig%20et%20al%202015.pdf), Eq. 7. High-pressure gas fugacity, interfacial chemistry, and boundary-layer flow are not modeled. In that model the liquid contrast is 48.5–49.7 times smaller than the gas comparison.

| Conditional calculation | Across 15 runs | Highest optical rise (AKS316–Ch3) |
|---|---:|---:|
| Literal 10 µm, published-style gas contrast | 7.71–14.68 s | 14.12 s |
| Same 10 µm geometry, illustrative aqueous contrast | 6.33–12.11 min | 11.66 min |
| 1 mm, same aqueous model and initial contact area | 10.55–20.18 h | 19.44 h |
| Ideal stagnant shrinking sphere, 90% transfer | 24.70–90.09 h | 83.48 h |

The first three entries are inventory divided by *initial* flux, not time-to-dissolve predictions. The last row is an actual numerical integration within a deliberately different idealized geometry: a single effective gas component (oxygen remains a fixed proportion of the gas), a perfectly quiescent unbounded liquid, fixed pressure and far-field concentration, and no motion other than changing radius. It uses the [Epstein–Plesset](https://doi.org/10.1063/1.1747520) liquid-side model without surface tension. Set θ=Dt/r₀², u=(r/r₀)², and γ=(C_interface−C_bulk)/C_gas. Then `du/dθ = −2γ(1 + √u/√(πθ))`. At 90% transfer, u=0.1^(2/3). Integrating the lower and upper derivatives obtained with 0≤√u≤1 gives analytic brackets for all 15 numerical values. For comparison, a fixed Sherwood number of 20 in a *separate steady-transfer* shrinking-sphere model would give 3.05–11.13 h. None of these geometries or mixing strengths was measured in these deployments.

## 3. What this changes, and what it does not

This is a numerical consistency check plus a model sensitivity analysis. A universal upper bound of less than a second does not follow from this table. The label/ratio mismatch alone does **not** bridge the gap to hours: with a thin liquid film, even the illustrative phase-boundary correction gives minutes. Whether gas remained through descent and pre-incubation, which volumes were exposed, whether the geometry was stable, and what local flow the stirrers created matter more than any one estimate. Natural production and an apparatus contribution are not mutually exclusive.

The gas-contamination hypothesis is not new. [Kononets et al.](https://doi.org/10.1016/j.jmarsys.2020.103475) directly document a shallow chamber incident, and note that it was not previously observed in their deeper deployments; [Downes et al.](https://doi.org/10.3389/fmars.2025.1721853) discuss alternative oxygen reservoirs and diffusion. The contribution here is reconstructing the displayed 15-row ratio discrepancy from source inputs and showing how the phase boundary and geometry affect this specific claimed exclusion. The paper's author-listed other lines of evidence are not adjudicated here. The study [has an editorial note](https://www.nature.com/articles/s41561-024-01480-8). This repository analysis has not been peer reviewed.

## Reproduce

Extended Data Tables 1–3 are in the [author manuscript](https://eprints.whiterose.ac.uk/216310/1/s41561-024-01480-8.pdf). Retrieve [Figure 1's source workbook](https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41561-024-01480-8/MediaObjects/41561_2024_1480_MOESM2_ESM.xlsx) directly (SHA-256 `6a1d40c1553625f1decc6f33dad1e59318cac11ee08f62174311904695b0a98b`). The workbook and article PDF are not redistributed here.

```sh
pip install openpyxl scipy
python analyze.py /path/to/figure1.xlsx > replay.json
python check.py replay.json
```

`check.py` independently checks integer-millisecond rounding, computes the alternative path length from the closed-form volume-to-area relation in centimetres, and directly integrates the transient radius equation to verify the analytic bounds. `results.json` contains only derived numbers. Review date: November 29, 2026. Research1 analysis assisted by AI, not an author correction or journal submission.
