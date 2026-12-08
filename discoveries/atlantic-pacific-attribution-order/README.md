# How the basin-attribution ranking changes when the comparisons use the same background

**Result.** In Tsuchida et al.'s published simulations of the 2023–2024 temperature records, adding the North Atlantic signal after the tropical Pacific is active warms the model substantially. But whether the Atlantic or Pacific has the larger contribution differs between the two models when the comparison uses the same background. In **MIROC6 in 2024**, one comparison nearly ties the basins (0.124°C versus 0.125°C); averaging over both possible orders gives **0.080°C Atlantic versus 0.169°C Pacific**. This is a model-table result, not a new causal estimate for Earth's warming.

## What was compared

The [paper](https://doi.org/10.1038/s41612-026-01598-z) uses four model experiments: neither basin's observed sea-surface temperature variation is prescribed (`H`, historical radiative forcing), tropical Pacific only (`P`), North Atlantic only (`A`), or both (`B`). The paper's comparison uses the Atlantic increment `B−P` and the Pacific increment `P−H`. That ordering is useful for asking whether adding the Atlantic improves a Pacific-only model. It does not put the basins on the same background when comparing their magnitudes.

We replayed the four published ensemble means in [Supplementary Table 1](https://static-content.springer.com/esm/art%3A10.1038%2Fs41612-026-01598-z/MediaObjects/41612_2026_1598_MOESM1_ESM.pdf), using both matched-background comparisons and a symmetric allocation:

- With the other basin inactive, compare `A−H` to `P−H`.
- With the other basin active, compare `B−P` to `B−A`.
- Average each basin's two increments. This gives an order-symmetric allocation of the combined warming `B−H`; it splits the fitted interaction `B−P−A+H` evenly. It is a convention, not an identification of which basin physically owns the interaction.

Both matched-background comparisons have the same signed difference, **`A−P`**. The symmetric allocation also has that difference.

| Model | Year | Atlantic second vs. Pacific first (°C) | Atlantic symmetric (°C) | Pacific symmetric (°C) | Atlantic share of combined simulated increment |
|---|---:|---:|---:|---:|---:|
| CM2.1 | 2023 | 0.149 vs. 0.038 | 0.1495 | 0.0375 | 80% |
| CM2.1 | 2024 | 0.166 vs. 0.121 | 0.188 | 0.099 | 66% |
| MIROC6 | 2023 | 0.090 vs. 0.073 | 0.0625 | 0.1005 | 38% |
| MIROC6 | 2024 | 0.124 vs. 0.125 | 0.080 | 0.169 | 32% |

In MIROC6 in 2024, the Atlantic/Pacific ratio is about **0.29** when both are evaluated as the first basin and **0.58** when both are evaluated as the second. The one near-equality comes from comparing across those contexts. Calculations use the displayed experiment means, so a derived number may differ by 0.001°C from a separately printed difference.

## How much of the rank difference survives ensemble uncertainty?

Keeping the displayed rounding uncertainty, subtracting the two marginal 95% Student intervals gives a conservative **at least 90% interval for an individual signed gap** without needing cross-experiment independence. This supports Atlantic over Pacific in CM2.1 in 2023 (lower gap bound +0.017°C) and Pacific over Atlantic in MIROC6 in 2024 (+0.003°C). The other two such intervals include zero. These are individual intervals and assume the marginal Student intervals are calibrated within each ensemble.

As a separate sensitivity under independence of the Atlantic-only and Pacific-only ensemble means, a rounding-conservative Welch-style check yields four-comparison Bonferroni p-value upper bounds of 0.011 and 0.031 for the same two rows. It uses the smaller group's degrees of freedom as a conservative bound. Neither calculation measures structural uncertainty across climate models. The interaction point estimates vary, but the ranking calculation does not rely on declaring an interaction significant.

The main combined-run observation is unchanged. Based on the table's GISTEMP anomalies (0.558°C and 0.665°C relative to 1991–2020), both combined-run means are closer to observations than their Pacific-only counterparts in both years. The audit narrows the separate claim about relative basin magnitude; it does not show that Atlantic warmth was unimportant. The authors' CM2.1 and MIROC6 monthly model outputs are not publicly supplied, so we do not reconstruct the simulations, attribute remote warming from observations, or extrapolate this ranking into a future forecast.

## Reproduction

- [Supplementary Table 1](https://static-content.springer.com/esm/art%3A10.1038%2Fs41612-026-01598-z/MediaObjects/41612_2026_1598_MOESM1_ESM.pdf), SHA-256 `098a5d963f92a218a46f34d251e0011ae4ee352dbe90797f8c263cf765c193a0`. The entries in [means.csv](means.csv) were verified visually and from extracted text.
- Run `python3 allocate.py` (SciPy) and `python3 crosscheck.py` (standard library). The latter reconstructs the effects with a separate integer contrast matrix. See [the replay](replay.txt).

This is an AI-assisted audit of published ensemble summaries, not externally peer reviewed.
