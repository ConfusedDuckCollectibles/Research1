# How much did Amazon water storage move global sea level in 2024–2026?

**The 2025 slowdown reflects both an unusually dry 2024 and a return toward normal Amazon water storage in 2025. The same basin was not a large source of the July–August 2026 rebound.**

NASA and the [2025 State of the Climate](https://doi.org/10.1175/BAMS-D-26-0100.1) had already linked the 2025 slowing of sea-level rise to water shifting from ocean to land. This audit asks a narrower quantitative question: **what does the Amazon basin alone contribute to the change between the two annual rates, and did the stored water then leave in time to explain the 2026 summer rise?**

## What the numbers say

Both GravIS reductions put the basin's 2025 annual water storage within 2.4 cm of its own 2003–2022 calendar-month climatology, including the optional spatial-leakage adjustment. In 2024 it was **11.9–16.2 cm below** that baseline. This is a statement about basin-average stored water, not about rainfall, local floods, or drought impacts. It is compatible with heavy rainfall in parts of the basin and with reports of continued low discharge in other parts.

| Quantity | Range across the two reductions and leakage treatments |
|---|---:|
| Amazon storage change, 2023 to 2024, expressed as global sea-level equivalent | **+1.50 to +1.84 mm** |
| Amazon storage change, 2024 to 2025, expressed the same way | **−2.44 to −1.91 mm** |
| Difference between those two annual contributions, expressed as a slowdown | **3.43 to 4.10 mm** |
| Amazon storage change, Jan–Jun 2025 to Jan–Jun 2026 | **−0.18 to +0.09 mm** |
| Amazon storage change, Jul–Aug 2025 to Jul–Aug 2026 (GFZ, the available two-month record) | **+0.02 to +0.28 mm** |

The key distinction: the 2025 recharge alone gives roughly **2 mm** of sea-level equivalent. To explain an annual *slowdown*, the comparison must also count the water lost from the basin in the preceding year. The 3.43–4.10 mm combined swing is comparable in size to the observed annual-rate swing, but is not a fraction of variance or proof that the Amazon was the only contributor. Matched calendar-year means in the November 2026 data snapshots show a slowdown of **2.71 mm** in AVISO and **3.31 mm** in NASA's simple-gridded series. [NASA's January 2026 analysis](https://www.nasa.gov/earth/nasa-analysis-shows-la-nina-limited-sea-level-rise-in-2025/) reported a 5.1 mm swing. Its vintage and calculation are not reconstructed here; do not mix its headline with the matched recalculation as if they were identical products.

In July–August 2026, the global sea-level averages were **7.51 mm higher** than the same two months in 2025 in NASA's series and **7.99 mm higher** in AVISO. On that very same month comparison, the GFZ Amazon water loss had less than 0.3 mm of global sea-level equivalent in both leakage treatments. COST-G was available through July only, with a July-to-July term of +0.40 to +0.46 mm. The Amazon alone therefore does not supply the mass equivalent of that summer jump. This says nothing about what happened after the available Amazon observations.

## Method and limits

- Take equal-weight means of all 12 monthly basin values in 2023, 2024 and 2025, and of the named months in partial years. No missing months are filled for those comparisons. For the historical climatology, average the available 2003–2022 values within each calendar month, then give all 12 calendar months equal weight.
- Integrate the [GravIS basin polygon](https://gravis.gfz.de/basins/rivbas/river_basins.geojson) on a sphere. A spherical triangle sum and a boundary integral yield 5.89187 and 5.89158 million km². Multiply the basin water-height change by basin area, divide by 361 million km² of ocean and reverse the sign for the simple mass-equivalent estimate. For the slower annual rate, compute 2024 minus 2025 contributions, not just the 2025 contribution.
- Use the released water-storage field separately from the optional calculation subtracting the released spatial-leakage field. The two products process substantially shared GRACE/GRACE-FO observations, so these are sensitivity tests rather than independent instruments. Illustrative upper bounds on the formal raw-measurement standard deviation of the slowdown are 0.30 and 0.59 mm, found by summing absolute uncertainty-weighted monthly coefficients. They do not include leakage-model error, uncertainty in the ocean fingerprint, or other sources of systematic error.
- Bin the referenced altimetry cycle values by nominal decimal-year month, then give months equal weight. The AVISO input is filtered by two months; the NASA input is the unsmoothed column. Both draw on overlapping missions. The altimetry is a different observation from gravity, but does not measure the Amazon contribution separately. A uniform global sea-level equivalent is not a regional sea-level fingerprint and does not close the full sea-level budget. No causal La Niña counterfactual or change in long-term sea-level acceleration follows from these short windows.

## Replay

```sh
python3 replay.py --download
```

The five source URLs are in the script. Live archives can update; [results.txt](results.txt) records the input hashes and outputs from December 5, 2026. No third-party data files are bundled. The NASA file is a public mirror of the NASA-SSH text release dated November 30, 2026, [dataset DOI](https://doi.org/10.5067/NSIND-GMSV1). Data credit: [GravIS methods (Dahle et al.)](https://doi.org/10.5194/essd-17-611-2025), [COST-G RL02](https://doi.org/10.5880/COST-G.GRAVIS_02_L3_TWS), [GFZ RL06](https://doi.org/10.5880/GFZ.GRAVIS_06_L3_TWS), and [CNES/AVISO, CLS, LEGOS and Copernicus Marine Service](https://doi.org/10.24400/527896/AVISO-2025.010).

AI-assisted observational audit. Checks rerun against the cited inputs; not independently peer reviewed.
