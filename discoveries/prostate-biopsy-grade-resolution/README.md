# Prostate biopsy detection: separate Grade Group 2 from Grade Groups 3–5

Reanalysis of published aggregate trial counts, not an estimate of survival benefit and not clinical advice.

## What the counts can establish

In the [TRANSLATE randomized trial](https://www.thelancet.com/pdfs/journals/lanonc/PIIS1470-2045%2825%2900100-7.pdf#page=7), transperineal biopsy found Grade Group 2 or higher in 329 participants versus 294 with transrectal biopsy. The paper separately reports 123 versus 129 for Grade Groups 3–5. Subtracting these counts isolates **Grade Group 2 alone: 206 versus 165**. The 35 additional findings at the combined threshold therefore consist of 41 additional Grade Group 2 findings and six fewer Grade Group 3–5 findings.

Table 3 reports biopsy results for 547 of 562 transperineal and 540 of 564 transrectal assignments. Counting the reported cases per randomized participant, then assigning every unevaluable participant any grade or no cancer, gives the following deterministic bounds. Rates compare transperineal minus transrectal. The ranges are **not confidence intervals** and do not address sampling error.

| Outcome | Reported cases per randomized participant, difference | All allocations of the 39 unevaluable results |
|---|---:|---:|
| Grade Group 2 only | +7.40 pp | +3.14 to +10.07 pp |
| Grade Groups 3–5 | −0.99 pp | −5.24 to +1.68 pp |
| Grade Groups 2–5 | +6.41 pp | +2.16 to +9.08 pp |
| Difference between the Grade Group 2 contrast and the Grade Groups 3–5 contrast | +8.39 pp | +1.46 to +15.31 pp |

The final row uses joint allocations: one person cannot be assigned both Grade Group 2 and Grade Groups 3–5. Missing results alone cannot remove the positive point difference for Grade Group 2, or make the higher-grade contrast larger than the Grade Group 2 contrast. That does **not** establish a statistical interaction by grade or equivalence on higher-grade detection.

## What the newer repeat-biopsy trial cannot distinguish

The [PREVENT-2 public abstract](https://pubmed.ncbi.nlm.nih.gov/43131010/) reports 211 versus 171 Grade Group 2–5 findings, and 132 versus 176 Grade Group 1 findings, among 486 versus 475 evaluable biopsies. There were **343 versus 347 findings at any grade** (70.58% versus 73.05%), even though the combined Grade Group 2–5 rate was 7.42 percentage points higher in the transperineal arm. That is a change in the *mix* of detected grades, not an increase in the observed overall cancer detection rate in this repeat-biopsy trial. The abstract does not separate Grade Group 2 from Grades 3–5. In an intentionally conservative check allowing any split and grade assignment for the 79 omitted from the qualifying-biopsy analysis, the Grade Group 2–5 contrast ranges from −1.71 to +15.33 points. This is a hypothetical completion bound, not the trial’s estimate or a claim about why people were omitted.

The study team [suggested](https://obgyn.weillcornell.org/news/trial-adds-support-transperineal-prostate-biopsies) some Grade Group 1 cancers might have been detected at a higher grade by the alternative approach. This is possible. The two marginal distributions do not track the same patients under both techniques. At the exact reported point margins, a model in which nobody can receive a lower observed category under transperineal biopsy cannot reproduce the increase in negative results. This observation does not test that model statistically.

As a separate check, if the two trial indications (active surveillance and previous negative biopsy) had identical grade distributions across routes *within each indication*, a difference in their mix would need to be at least 14.86 percentage points more active surveillance in the transperineal arm, or 24.27 points less, to reproduce the three published category rates exactly. This gives a checkable threshold, not an estimate of the real arm imbalance. We did not verify arm-specific indication counts from the abstract.

**Bottom line:** TRANSLATE’s detection gain was concentrated in Grade Group 2, even under extreme assignments of missing results. PREVENT-2’s public totals do not show whether that same pattern holds in repeat biopsies. Neither comparison shows how many additional detections ultimately prevent metastasis or death.

Run `python check.py` to verify the integer inputs and exact bounds. It uses only published aggregate counts.
