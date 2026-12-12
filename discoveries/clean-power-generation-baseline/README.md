# The 2028 emissions trend changes when the power-generation baseline grows

Le Quéré et al.'s [published clean-energy scenario](https://www.nature.com/articles/s41558-026-02821-8) projects higher global fossil CO₂ emissions in 2028 than in 2027 in its central accelerated-deployment case. In the [released code and tables](https://doi.org/10.5281/zenodo.23641596), the conversion from a projected solar-and-wind **share** to generation in that case holds each country's total generation at its 2026 level. We kept the projected shares, the current-deployment floor, electric vehicles and the GDP-linked emissions path unchanged, then grew total generation only in that conversion. At 3.6% annual growth, the sign flips: a **128 million tonne increase** from 2027 to 2028 becomes a **60 million tonne decrease**. Emissions in 2028 are still above 2025 in this test.

### Results

Values below are billions of tonnes of CO₂ (GtCO₂). Each level is measured against the same archived 2025 baseline.

| Generation used to convert renewable shares | 2027 vs 2025 | 2028 vs 2025 | 2028 vs 2027 |
| --- | ---: | ---: | ---: |
| Fixed at 2026, as archived | +0.427 | +0.556 | +0.128 |
| 3.6% annual growth in every country | +0.288 | +0.228 | −0.060 |
| 3.8% in 2027, then 3.6% in 2028 | +0.279 | +0.217 | −0.062 |
| Each country's observed 2019–2025 growth rate | +0.251 | +0.145 | −0.106 |
| 3.6% outside China; China held flat | +0.385 | +0.450 | +0.065 |

The uniform growth rate at which 2028 first matches 2027 is **2.56% per year** in the replay. It takes **5.78%** for 2028 to match 2025, with the other inputs held fixed. At 3.6%, the share of modeled demand-related emissions growth from 2025 to 2028 offset by clean technology moves from **78.6% to 91.2%**. China supplies about two-thirds of the additional avoided emissions in that test. Capping solar and wind generation at each country's corresponding total generation moves the two break-even rates slightly, to 2.58% and 5.78%, and does not change the sign at 3.6%.

### What changed, and what didn't

For each country and year, reconstruct the paper's fitted renewable share and multiply it by the alternative total generation. Keep the higher of that result and the archived current-deployment floor. Apply the archived country-specific coal and gas shares and emission factors to the change in renewable generation, then subtract the sum from the archived central accelerated-emissions series. A separate calculation starts from the archive's already-computed country projections; both routes agree. The rates are sensitivities: the [IEA's Electricity 2026](https://www.iea.org/reports/electricity-2026/executive-summary) projects average global demand growth of 3.6% over 2026–2030; its [mid-year update](https://www.iea.org/reports/electricity-mid-year-update-2026/executive-summary) projects 3.8% in 2027. Neither figure is a country-specific generation forecast or an IEA prediction of the tested 2028 emissions result.

This is **not** a new global emissions forecast or evidence of a durable peak. The diagnostic asks what happens if power growth is already represented on the model's gross-demand side but has not been used in converting renewable shares to output. It does not determine how much of that growth is represented there, or the actual marginal fossil generation displaced. If the alternative also introduced more than about 60 million tonnes of net emissions in 2028 relative to 2027 that are not already in the model, it could erase the tested decline. The original scenario envelope already accommodates declines under some assumptions; this replay isolates one route to a sign change in the **central** line.

### Reproduce

Download the authors' `Clean_energy_avoided_emissions.zip` from [Zenodo record 23641596](https://zenodo.org/records/23641596), then run `python3 replay.py Clean_energy_avoided_emissions.zip`. The replay checks the archive SHA-256 and reads only the published CSVs; it does not run archived scripts. This AI-assisted sensitivity check has not been externally reviewed.
