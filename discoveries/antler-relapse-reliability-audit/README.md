# ANTLER relapse reliability: 0.84 in the text, about 0.74 from the table

The public ANTLER trial report gives **Cohen’s κ of 0.84** for agreement between two administrations of its depression-relapse interview. Its published 396 paired classifications instead give **κ = 76/103 ≈ 0.738** under the standard formula. This reproducibility note concerns a measurement check in the NIHR report, not a new estimate of the antidepressant treatment effect.

## What the table shows

| Second interview / first interview | No relapse | Relapse |
|---|---:|---:|
| No relapse | 301 | 18 |
| Relapse | 15 | 62 |

- The two interviews agreed on 363/396 classifications (91.67%) and differed on 33/396 (8.33%).
- Their marginal totals imply chance agreement of (319 × 316 + 77 × 80)/396² = 68.21%.
- Cohen’s κ subtracts chance agreement and divides by the maximum improvement over chance: (91.67% − 68.21%)/(100% − 68.21%) ≈ 0.738, using unrounded values. An independent exact-integer determinant calculation returns the same value.
- Ordinary linear or quadratic weighting does not change κ for a binary outcome. Holding the printed margins fixed, no integer 2×2 table yields a standard κ that rounds to 0.84. The result is therefore not rounding of these margins.

The reported value appears in the text and Table 4; the cell counts appear in Table 5. The text separately reports κ = 0.84 for agreement by month of relapse and κ = 0.74 for a different case definition. The printed material does not establish why the binary Table 4 figure and Table 5 counts disagree or which is intended. The reconstruction is conditional on Table 5 being the correct input. A focused check did not identify a published correction; this is not an assertion of priority.

## What this does not change

The [main ANTLER trial](https://doi.org/10.1056/NEJMoa2106356) reported relapse in 135/240 participants assigned to discontinue and 92/238 assigned to continue. This audit neither revises those counts nor disputes the randomized comparison as reported. Test–retest disagreement is not the number of wrong diagnoses, and repeatability does not determine whether depressive symptoms were precipitated by withdrawal or represented relapse for another reason. The paired assessments were mostly at week 26; the table is not split by arm and does not identify differential misclassification or measure it over the whole trial.

Source: Duffy L, Clarke CS, Lewis G, et al. *Antidepressant medication to prevent depression relapse in primary care: the ANTLER RCT*. NIHR Journals Library, *Health Technology Assessment* 25(69), 2021. [Methods, Tables 4–5](https://doi.org/10.3310/hta25690); [published PDF copy, printed pp. 19–20](https://eprints.whiterose.ac.uk/id/eprint/219955/1/3038159.pdf#page=46). Only the four numeric cell counts are reproduced from Table 5; no participant-level data or article figures.

Reproduce with `node replay.cjs`; expected output is in [expected.json](expected.json). AI-assisted numerical reporting audit, not peer reviewed.
