# North Atlantic and Pacific warming: what changes when attribution order is reversed?

**Result.** Both climate models give a warmer 2023–2024 when observed North Atlantic sea-surface temperature anomalies are imposed alongside observed tropical-Pacific anomalies. But the two models do not give the same answer to *how much of that warming belongs to each basin*. In 2024, the change in the Atlantic contribution when the Pacific constraint is added is −0.044 °C in CM2.1 and +0.088 °C in MIROC6 (about +0.089 °C using the authors' rounded difference rows). For that year MIROC6's Atlantic-only contrast is only about 0.036 °C, whereas the Atlantic contrast conditional on the Pacific is 0.124 °C. This is an attribution sensitivity, not an estimate of a real-world interaction.

## Calculation

Read the annual ensemble means from Supplementary Table 1 of [Tsuchida et al. (2026)](https://doi.org/10.1038/s41612-026-01598-z), in °C relative to 1991–2020 as specified by the paper. HIST is radiative forcing alone; TP and NA additionally constrain observed tropical Pacific and North Atlantic SST anomalies, respectively; BOTH imposes both constraints. The unconstrained basin is not held at a fixed or neutral temperature: it is free to respond to the imposed forcing.

The interaction of these *experimental constraints* is `BOTH − TP − NA + HIST`. It simultaneously measures the shift in the Atlantic marginal when the Pacific constraint is imposed and the shift in the Pacific marginal when the Atlantic constraint is imposed. It is not a model-free separation of the true effects of physical processes. A symmetric descriptive allocation averages the two possible orderings, splitting this interaction equally. It does not privilege one ordering as causal.

| Model and year | Atlantic first | Atlantic second | Pacific first | Pacific second | Joint increment | Interaction | Equal-order Atlantic / Pacific |
|---|---:|---:|---:|---:|---:|---:|---:|
| CM2.1 2023 | .150 | .149 | .038 | .037 | .187 | −.001 | .1495 / .0375 |
| CM2.1 2024 | .210 | .166 | .121 | .077 | .287 | −.044 | .188 / .099 |
| MIROC6 2023 | .035 | .090 | .073 | .128 | .163 | +.055 | .0625 / .1005 |
| MIROC6 2024 | .036 | .124 | .125 | .213 | .249 | +.088 | .080 / .169 |

Values are based on displayed absolute means; the published 2024 MIROC6 Atlantic-first difference is .035, not .036 from the displayed means (a difference of one unit in the last displayed decimal). In MIROC6's 2023 point estimates the basin ranked larger flips when the order is reversed. In CM2.1 both orders rank the Atlantic larger in both years. The 2024 interaction magnitudes are about 15% and 35% of the respective joint increments.

A small global interaction need not mean every region behaved additively. Supplementary Table 2 yields CM2.1 2023 interactions of −.027 °C from the Northern extratropics, +.017 °C from the Southern extratropics, and +.010 °C from the tropics. Those are area-weighted **contributions to global mean**, not regional mean temperatures; they cancel at the displayed precision. In 2024 the respective terms are −.044, −.007, +.004 °C; they sum to −.047, close to but not exactly the separately printed −.044 global interaction. We leave that 0.003 °C mismatch visible rather than adjusting any component.

## Uncertainty and limits

Using displayed ensemble SDs and sample sizes, independent means, and a Welch–Satterthwaite approximation, illustrative 95% intervals for the interactions are [−.083, .081] and [−.144, .056] in CM2.1 and [−.017, .127] and [.005, .171] in MIROC6. The last lower endpoint is close to zero. Alternatively, combining the published MIROC6 2024 5th–95th-percentile half-widths on the two disjoint contrasts in quadrature gives about .103 °C, wider than the .089 °C interaction. That alternative is an illustration assuming normality and independent contrasts, not an exact reconstruction of the authors' uncertainty procedure. Unknown correlations between ensemble means and the larger question of model structural uncertainty are not settled by the table. Models also use different radiative-forcing scenarios. These results do not establish a common sign for a physical interaction or negate the study's positive joint-versus-Pacific-only point estimates.

## Reproduce

- Source: Tsuchida, Kosaka, Kataoka et al., *npj Climate and Atmospheric Science* 9, 251 (7 December 2026), [article](https://doi.org/10.1038/s41612-026-01598-z), [publisher supplement PDF](https://static-content.springer.com/esm/art%3A10.1038%2Fs41612-026-01598-z/MediaObjects/41612_2026_1598_MOESM1_ESM.pdf). The small numerical transcriptions are from Tables 1–2 of the [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) article; column names and format were changed.
- `python check.py` (Python 3 and SciPy) reads the transcriptions in `model.csv` and `regions.csv` and reproduces `results.txt`.
- Save the publisher PDF as `sup.pdf`; `python check_source.py sup.pdf` (Python 3 and Poppler `pdftotext`) checks the source hash and independently reconstructs the interaction from both the means and the authors' printed pairwise differences. See `source-results.txt`.
- This is a replay of reported summaries, not of the simulations. The article says the full simulations and analysis code are not publicly released.
