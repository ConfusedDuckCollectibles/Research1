# KEYNOTE-C93: when did the progression benefit accumulate?

The [randomized KEYNOTE-C93 interim report](https://pubmed.ncbi.nlm.nih.gov/42933458/) found longer centrally reviewed progression-free survival with first-line pembrolizumab than with chemotherapy for advanced mismatch repair-deficient endometrial cancer. Overall survival did not meet its prespecified significance threshold. This aggregate replay asks how much of the progression advantage accumulated early versus later, whether it also appears with investigator assessment, and how much depends on censoring.

## The average advantage was later, not uniform

The trial's Supplement Table S5 gives cumulative restricted mean progression-free survival differences (area between the treatment curves) at six and 36 months: −0.33 and +6.82 months, respectively. Subtracting the two gives **+7.15 progression-free months accumulated during months 6–36**, counting everyone from randomization, not only those alive and progression-free at month six. The first-six-month estimate is consistent with no difference (published 95% CI −0.69 to +0.03). The approximate conservative Wald interval for the 6–36 difference is +3.41 to +10.89 months: the standard error of a difference cannot exceed the sum of the marginal standard errors, so the calculation allows any correlation between the published estimates. This is not a prespecified test or an exact confidence calculation.

Raster digitization of the corrected [public supplement](https://ars.els-cdn.com/content/image/1-s2.0-S0140673626020957-mmc1.pdf) Figures S1–S2 gives an independent assessment-method comparison. The amounts are mean months accrued before the corresponding outcome, not differences in medians.

| Assessment / endpoint | Months 0–6 | Months 6–36 | Months 0–36 |
| --- | ---: | ---: | ---: |
| Central PFS, published cumulative areas differenced | −0.33 | +7.15 | +6.82 |
| Investigator PFS, approximate digitization | −0.27 | +6.15 to +6.16 | +5.88 to +5.89 |
| Investigator PFS2, approximate digitization | −0.05 to −0.06 | +3.27 to +3.28 | +3.21 to +3.23 |

PFS2 measures time from randomization to a subsequent progression after new treatment, or death, as defined in the [trial record](https://clinicaltrials.gov/study/NCT05173987). It compares the starting strategies including their subsequent care, not isolated drugs or overall survival. Digitization ranges are agreement between two color extraction thresholds, not sampling intervals. The point estimates show a later advantage in both first-progression assessments and a smaller advantage on PFS2; they do not establish early harm, or a mechanism for the later difference.

## What holds without assumptions about censored participants

The risk tables in Figures S1 and S2 give initial, at-risk and cumulative censored counts at each landmark. Subtracting the last two from the first gives the counted events; assigning unknown censored outcomes every possible way gives a sharp empirical event-risk contrast. At **12 months**, the investigator PFS event difference remains favorable under every assignment (−28.43 to −14.40 percentage points), as does the PFS2 difference (−10.57 to −9.23 points). At **36 months** both such intervals include zero; the plotted long-horizon difference relies on survival-estimation assumptions about censoring. These are fixed-time data bounds, not confidence limits.

## Assessment disagreement and switching

The appendix does not support a single participant-level concordance table. Table S3 shows **63** pembrolizumab participants with progression by blinded central review. Its footnote c identifies **at least 11** centrally progressed patients who had not developed investigator-confirmed progression by cutoff. At most **52** of the 63 could therefore have progressed by both readings. But if Table S8's **57** centrally assessed cases among 71 investigator-progressed patients are read as a common-cutoff overlap, it implies only **six** central-only patients. The four cells of a shared 2×2 table cannot simultaneously satisfy those figures. Different analysis rules, timing or denominators could explain the difference; the public tables do not establish which. We do not estimate a disagreement rate from these incompatible margins. The separate progression curves still show a later advantage by both assessments.

Table S3 also shows that 75 of 88 chemotherapy-arm participants with centrally documented progression subsequently received PD-1/PD-L1 treatment, compared with 87 of 150 when all assigned chemotherapy patients are the denominator. The two denominators answer different questions. Table S9 presents three exploratory switching-adjusted overall-survival estimates with different conclusions about whether the interval excludes one. We have not re-estimated those models or inferred a no-switch survival benefit.

Run `python aggregate.py` (standard library) and `python trace.py` (PyMuPDF, Pillow and NumPy, with the linked corrected supplement saved as `mmc1.pdf`). The trace integrates extracted colored steps for the first 36 months; it does not reconstruct individual participant data. See `source.sha256`, `aggregate.out` and `trace.out`. This reproducible audit is not treatment guidance or an externally reviewed reanalysis.
