# Did Earth's land carbon sink strengthen again in 2026?

**The 2025 rebound shows up across methods. The apparent extra gain in 2026 does not.** A comparison in the November 2026 *Global Carbon Budget* discussion preprint gives an increase of roughly half a billion tonnes of carbon per year. It compares **two different ways of estimating the sink**. Use the same calculation for both years and the 2026 projection is nearly identical to the 2025 estimate, before land-use emissions.

| Comparison in the 2026 release | 2025 | 2026 projection | Change |
|---|---:|---:|---:|
| 2025 vegetation models vs. 2026 carbon ledger | 3.635783 | 4.098177 | +0.462394 |
| Carbon ledger both years, before land-use emissions | 4.101341 | 4.098177 | −0.003165 |
| Carbon ledger both years, after land-use emissions | 2.913465 | 2.711300 | −0.202165 |

All figures are central estimates in gigatonnes of **carbon** per year (GtC/yr), not gigatonnes of CO₂. The table retains extra digits solely to make the calculations auditable. Neither the near-zero gross change nor the nominal net decline establishes the direction of real change in 2026.

## What the comparison measures

The vegetation-model estimate and the ledger estimate are not interchangeable. The ledger estimate, or **residual**, is what remains after accounting for fossil emissions net of cement carbonation, land-use emissions, growth in atmospheric CO₂, and ocean uptake. Before subtracting land-use emissions again to get net atmosphere-to-land uptake, it is directly comparable to the gross vegetation-model estimate. In years when both methods are available, their difference is the carbon-budget imbalance. In the 2026 projection the ledger is closed by construction; the workbook's land-sink entry is the residual, not a separate vegetation-model result.

The preprint reports both 2025 estimates in §3.7.3. Its next section compares the 2026 residual (4.1) against the 2025 vegetation-model estimate (3.6). The exact bridge is:

`cross-method change = same-residual change + 2025 imbalance ≈ −0.003165 + 0.465558`.

This is an accounting identity, not evidence of an additional recovery. It does not revise any of the authors' emissions or sink estimates.

## What did rebound in 2025?

The 2024→2025 gross rebound was +1.404 GtC/yr in the vegetation models and +3.695 GtC/yr in the ledger. The change in the budget imbalance is +2.291 GtC/yr, or 62% of the ledger rebound; that fraction is a **difference between estimates**, not attribution to a physical cause. The preprint's atmospheric-inversion ensemble also supports a net rebound (§3.8), but does not validate the projected 2026 change.

The historical record depends on the metric. In the same 1959–2025 workbook series, 2025 was the highest gross vegetation-model sink and the fifth-highest gross residual sink. After land-use emissions, its net residual was the largest central estimate, but ahead of 2011 by only 0.0047 GtC/yr. Those ranks are descriptive, not statistical tests. The preprint's reported residual uncertainties (±1.1 for 2025 and ±0.7 for the 2026 projection) dwarf the nominal gross change; this audit does not estimate covariance or calculate a confidence interval for their difference.

## Reproduce

Download the November 2026 **global** workbook from the [Global Carbon Project data hub](https://globalcarbonbudget.org/the-data-hub-2026/the-latest-gcb-data-2026/) ([workbook snapshot](https://globalcarbonbudget.org/download/3700/?tmstv=1793961822)). Run:

```sh
python3 replay.py Global_Carbon_Budget_2026.xlsx
# Optional second check (requires openpyxl):
python3 crosscheck.py Global_Carbon_Budget_2026.xlsx
```

Use the actual downloaded filename. The standard-library replay checks the workbook hash, reads the cached values directly from XLSX XML and checks the ledger identity for all 68 entries. The second reader imports via openpyxl, recalculates with independently ordered arithmetic, and checks agreement. See [expected output](results.txt). Source workbook files are not redistributed.

**Source and credit:** Friedlingstein et al., [*Global Carbon Budget 2026*](https://doi.org/10.5194/essd-2026-895), discussion preprint, §§3.7.3–3.8; Global Carbon Project and participating land modelling groups, [data release](https://doi.org/10.18160/GCP-2026). This is an AI-assisted, non-peer-reviewed reanalysis of published estimates, not an independent measurement or a claim about a long-run trend.
