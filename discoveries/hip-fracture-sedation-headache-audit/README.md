# Hip-fracture sedation trial: the headache claim does not reproduce from the published counts

A 2026 randomized trial comparing dexmedetomidine and propofol during spinal anesthesia for hip fracture reported fewer postoperative headaches with dexmedetomidine and called the difference statistically significant. The direction matches the counts, but the stated significance does not reproduce with the two-sided count-based tests described in the paper.

| Published counts | Dexmedetomidine | Propofol | Two-sided Pearson p | Two-sided Fisher p |
|---|---:|---:|---:|---:|
| Postoperative headache (secondary) | 7/422 | 14/412 | 0.1090 | 0.1250 |
| Delirium within 72 h (primary) | 17/422 | 32/412 | 0.0217 | 0.0266 |

**Headache.** The paper reports p = .040 in Table 3 and in the results. Its main text gives the counts above; the abstract assigns the two percentages in the opposite textual order to its stated finding. From the counts, the crude difference (dexmedetomidine minus propofol) is −1.74 percentage points; an approximate unadjusted 95% interval is −3.87 to +0.39 points. The published statistical methods specify two-sided chi-squared or Fisher tests for adverse events, with no multiplicity adjustment. The aggregate data cannot check an unreported adjustment or tell whether the counts or p-value need correction.

**Main result unchanged.** The prespecified 72-hour delirium comparison remains below .05 with both count-based tests. That randomized comparison was between two sedative drugs during spinal anesthesia; it does not test whether avoiding sedation altogether prevents delirium. This is a reporting check, not a treatment recommendation.

Source: Zhang L, Su Z, Zhang X. *Postoperative Delirium After Dexmedetomidine versus Propofol Sedation in Older Adults Undergoing Hip Fracture Surgery with Spinal Anesthesia: A Randomized Controlled Trial* (2026). [Article](https://doi.org/10.2147/DDDT.S613342), [publisher PDF, statistical methods and Tables 2–3](https://www.dovepress.com/article/download/117851), [trial registry](https://clinicaltrials.gov/study/NCT03346226). A focused check did not locate a published correction. Only aggregate numeric facts are used here; no article figures, quotations, or participant records. AI-assisted reporting audit, not peer reviewed.

Reproduce with `node replay.cjs`. Fisher’s two-sided calculation is cross-checked by exact integer hypergeometric weights; the Pearson statistic is checked using its determinant and pooled-score formulas. [Expected output](expected.json).
