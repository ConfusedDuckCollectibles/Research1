# The north–south glacier loss gap reversed in 2025

[Wang and Hughes](https://doi.org/10.1038/s41612-026-01606-2) followed 12 Scandinavian glaciers through 2024 and reported much faster recent ice loss in the northern half of their sample. In the same 12 glaciers, published field records show that the northern six **lost less on average** than the southern six in 2025. The north still lost mass on average. This is a one-year reversal, not evidence that long-term melting has stopped.

| Balance year | Northern six | Southern six | North minus south |
| --- | ---: | ---: | ---: |
| 2024 | −3.270 | −1.267 | −2.004 |
| 2025 | −0.417 | −0.922 | +0.505 |

Numbers are metres of water equivalent, averaged equally across glaciers. Negative values mean a glacier lost more mass than it gained. The observations are from the national sources below. The [February 2026 WGMS archive](https://doi.org/10.5904/wgms-fog-2026-02-10) yields the same 2024 gap and a slightly different 2025 gap, +0.495 m, before substituting the newer source values.

**The 2024 season drives the sign of the preceding decade's comparison.** In the same complete WGMS panel, the average north-minus-south difference was +0.067 m/year for 2015–2023 and −0.140 m/year for 2015–2024. Of the ten possible one-year omissions from the latter window, only omitting 2024 changes the sign. This does not show that the earlier small positive average is statistically different from zero or establish a future regional ranking.

**Both seasons contributed to the northern improvement.** The northern mean winter balance increased by 1.143 m between the two balance years, and its mean summer balance became 1.710 m less negative. That is about 40% winter and 60% summer of the change in these measured seasonal balances. It does not identify how much to attribute to separate weather mechanisms.

## Two conflicting signs in the Tarfala releases

- **Rivgojiehkki (Riukojietna):** the 2025 net column prints +0.469 m. But winter plus summer, 1.552 − 2.021, equals **−0.469 m**, and the published cumulative balance also falls by 0.469 m. WGMS agrees with the negative value. We use the negative value; keeping the printed positive value would make the regional reversal larger.
- **Moarhmmáglaciären (Mårmaglaciären):** the 2025 cumulative column prints +22.944 m. The 2024 cumulative value of −22.057 m plus the 2025 balance of −0.887 m gives **−22.944 m**. This sign does not change the annual result.

These are reconciliation checks, not changes to either source dataset. The Tarfala annual value for Rabots Glaciär also differs slightly from the earlier WGMS archive (−0.619 m versus −0.588 m); we use −0.619 m from the original observing station's current release, which agrees with its seasonal entries.

## Sensitivity

The 2025 gap stays positive after removing any one glacier. Removing one from **each** region can erase it: omitting northern Engabreen and southern Ålfotbreen gives −0.0018 m. Weighting the selected glaciers by fixed 2024 area instead gives gaps of −2.781 m in 2024 and +0.521 m in 2025. Neither weighting represents the full glacier inventory. Under an illustrative simultaneous error test allowing every Norwegian value to move adversely by 0.30 m and every Swedish value by 0.05 m, the 2025 gap stays above +0.071 m. These scales are taken from WGMS metadata for the 2025 records, not interpreted as simultaneous confidence limits for the revised data.

## Sources and replay

- [Wang and Hughes, Fig. 1](https://doi.org/10.1038/s41612-026-01606-2) defines the fixed glacier panel; [WGMS FoG 2026-02-10](https://doi.org/10.5904/wgms-fog-2026-02-10) supplies observations for the full matched decade. Save the [WGMS archive](https://wgms.ch/downloads/DOI-WGMS-FoG-2026-02-10.zip) as `wgms.zip`.
- Norwegian field reports: [2024](https://publikasjoner.nve.no/rapport/2025/rapport2025_27.pdf) and [2025](https://publikasjoner.nve.no/rapport/2026/rapport2026_41.pdf), Table 1-1 in each. Save as `nve24.pdf` and `nve25.pdf`.
- Download the CSVs from the four Tarfala Research Station dataset pages (version 2): [Rivgojiehkki](https://doi.org/10.17043/tarfala-rivgojiehkki-surface-mass-balance-2), [Rabots](https://doi.org/10.17043/tarfala-rabot-surface-mass-balance-2), [Storglaciären](https://doi.org/10.17043/tarfala-storglaciaren-surface-mass-balance-2), and [Moarhmmáglaciären](https://doi.org/10.17043/tarfala-marma-surface-mass-balance-2). Save them as `rivgojiehkki.csv`, `rabot.csv`, `storglaciaren.csv`, and `marma.csv`.

```sh
pdftotext -layout nve24.pdf nve24.txt
pdftotext -layout nve25.pdf nve25.txt
python replay.py
node verify.mjs                         # separate integer-mm check; requires unzip
```

This analysis reuses field observations, not the paper's imputed series or emissions-scenario simulations; it does not test the long-term projections. Not peer reviewed.
