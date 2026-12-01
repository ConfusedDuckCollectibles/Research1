# Checking the DO-HEALTH aging-clock conversion

**Reporting audit · December 1, 2026 · Not peer reviewed**

A 2025 [Nature Aging analysis](https://doi.org/10.1038/s43587-024-00793-y) of 777 Swiss participants in the randomized DO-HEALTH trial summarized its omega-3 aging-clock results as 2.9–3.8 months. The published conversion examples reproduce that range, but do not match the treatment contrasts and clock-specific standard deviations in [Extended Data Table 3](https://www.nature.com/articles/s43587-024-00793-y.pdf#page=20).

| Age-acceleration clock | Adjusted contrast (SD units) | Table 3 SD (clock years) | Implied contrast (clock months) |
| --- | ---: | ---: | ---: |
| PC-PhenoAge | −0.16 | 0.49 | **−0.94** (nominal 95% CI −1.76 to −0.12) |
| GrimAge2 | −0.32 | 1.99 | **−7.64** (nominal 95% CI −14.09 to −1.43) |

These are approximate re-expressions of the rounded, adjusted contrasts, not a reanalysis or revised clinical estimates. Negative values mean the score changed less in the omega-3 group than the comparison group. They are **not** months of life gained or evidence that whole-body aging slowed by that amount. DunedinPACE measures a rate, so the table does not convert it to months.

### Where the discrepancy comes from

The [Methods, Standardization of effect sizes](https://www.nature.com/articles/s43587-024-00793-y.pdf#page=7), describe subtracting the common mean from each clock's change scores and dividing by the clock's standard deviation before modeling. Table 3 labels the results as adjusted regression coefficients comparing randomized groups. When undoing the standardization for a **difference**, the common mean cancels: if the clock-scale value is mean + SD × z, the contrast between two values is just SD × (z₁ − z₀). Multiply that by 12 to express clock years in months. This leaves the original standardized estimates, direction of effects, and statistical tests unchanged.

The table note first describes the scale-only calculation. Its examples then add the PC-PhenoAge mean to both contrast calculations, and the second example uses the PC-PhenoAge SD (0.49) instead of the GrimAge2 SD listed in the table (1.99). The two worked examples yield about −2.86 and −3.80 months. That arithmetic explains the range in the paper but does not justify it as a between-group effect.

### Check it

Run `node replay.cjs` from this folder. It uses only the published aggregate estimates and checks both direct rescaling and cancellation at multiple arbitrary baselines. No access to participant records, statistical model refitting, correction by the journal, or external review is claimed. The [parent trial's clinical-outcome report](https://doi.org/10.1001/jama.2020.16909) is separate; this audit does not estimate clinical benefit or make a supplement recommendation.

AI-assisted source review and calculation. Verify the source table and Methods before citing this audit.
