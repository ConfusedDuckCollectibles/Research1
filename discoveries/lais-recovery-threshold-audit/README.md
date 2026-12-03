# Did the LAIS stroke trial show how patients recovered?

**The trial showed more patients reached its primary recovery threshold. The published groups do not tell us which patients crossed it.** An exact replay shows how much this interpretation depends on assuming that few patients would do worse on treatment.

[Li and colleagues’ randomized LAIS trial](https://doi.org/10.1001/jama.2026.16557) reported a 13.28 percentage-point increase (95% CI 7.24 to 19.32) in reaching modified Rankin Scale (mRS) grades 0 or 1 at 90 days. Grade 1 generally means a person can still do their usual activities despite symptoms. At grade 2, a person can look after their own affairs but cannot do everything they used to. Both can live independently. Adding grade 2 to the published ordinal distribution gives 78.4% versus 78.9%, using rounded Table 2 percentages. The adjusted difference for Barthel Index ≥95, a separate measure of daily function, was 0.31 percentage points (95% CI −5.50 to 6.12). These are different questions from the positive primary end point.

## What the result does and does not identify

The group totals make a shift from grade 2 to grade 1 an attractive explanation. But nobody was observed both with and without loberamisal. We constructed hypothetical joint distributions using the same Table 2 percentages, within rounding, to see which explanations the totals allow.

| Interpretation of the same totals | Grade 2 without treatment → grade 1 with treatment | Any worse grade with treatment |
| --- | ---: | ---: |
| No direct transition from 2 to 1 | 0.00% | At least 11.42% |
| As little worsening as mathematically possible | 11.04% to 13.26% | 0.38% |
| Most direct transitions allowed by these totals | 21.08% | Depends on how other patients are paired |

All rows are mathematical possibilities, not clinical estimates of who benefits or is harmed. The 11.42% uses one set of exactly normalized percentages. Allowing every published grade percentage to vary within its rounding interval, the conservative bound is **at least 11.3% worse somewhere on the scale if nobody made the direct 2→1 transition**. More generally, if at most 2% of patients would have a worse grade on treatment, at least 9.3% would have to make the direct transition in a distribution matching the printed totals. No such upper limit on worsening was measured in LAIS.

### Why the bound holds

Let C and T denote the hypothetical grades without and with treatment. The net deficit at grade 2, P(C ≤ 2) − P(T ≤ 2), equals the mass crossing that boundary in the worse direction minus the mass crossing in the better direction.

A net gain in grade 1 can come from grade 0 (a worsening), grade 2 (the direct transition), or a grade of 3 or higher (a crossing of the grade-2 boundary). Ignoring outflows from grade 1 gives an upper bound on its gain. A crossing from 3–6 to 1 is counted within the favorable crossings of the grade-2 boundary. Combining the two relationships gives:
```
any worsening + direct 2-to-1 improvement
    >= (grade 0 + grade 2 without treatment)
       - (grade 0 + grade 2 with treatment).
```
The published percentages put the right side at 22.7 + 21.1 − 24.5 − 7.8 = 11.5 percentage points. The four values can each be off by at most 0.05 percentage point because of rounding, giving the 11.3-point lower bound. The two types of worsening used in the proof are disjoint: going from 0 to 1, and going from 0–2 to 3–6.

## What this leaves open

This is an identification bound on published point estimates, **not a confidence interval**. It does not account for sampling uncertainty, cannot establish harm, and is not a reanalysis of the prespecified primary comparison. Table 2’s ordinal percentages are a separately reported set of rounded multiple-imputation estimates and do not reproduce the binary primary estimate exactly; we did not force them to. We did not replace the observed safety deaths with the imputed ordinal death-category percentages. The trial did not enroll thrombectomy patients, and this audit does not answer how treatment would perform in that population.

An independent trial that reports the full 90-day scale, daily functioning, and return to usual activities would help test whether the gain extends beyond this cutoff. None of those measurements, on its own, reveals an individual’s counterfactual outcome.

## Reproduce

- `python check.py` constructs and validates synthetic joint distributions with an exact integer flow algorithm. It needs only the Python standard library.
- `python independent.py` checks the fixed and rounding-sensitive bounds with a separate linear-program formulation (SciPy).
- Main input: [JAMA trial report, Table 2 and Figure 2](https://jamanetwork.com/journals/jama/fullarticle/2854043?guestAccessKey=ffafdc1a-e4db-4eb6-8364-2f1a2a8c0215&linkId=1007438319). There are no patient records in this repository.

This is an independent research note, not peer reviewed or medical advice.
