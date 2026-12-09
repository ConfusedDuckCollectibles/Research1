# In the RaDaR trial, confidence was less useful for telling right from wrong

**Independent aggregate reanalysis; not peer reviewed.** [Chen et al.](https://doi.org/10.1038/s41591-026-04765-0) found that physicians with RaDaR and internet search scored higher than physicians with search alone on rare-disease vignettes. The paper also flagged more confidence when responses were wrong. The aggregate data quantify a distinct problem: the five-point confidence rating was almost uninformative for sorting correct from incorrect responses in the AI arm. High-confidence responses were **exactly 50% correct in each arm**, even though the AI arm labeled more responses high-confidence.

## More correct answers overall, but weaker confidence ranking

We reconstructed the integer counts from [Extended Data Figure 3B's aggregate workbook](https://static-content.springer.com/esm/art%3A10.1038%2Fs41591-026-04765-0/MediaObjects/41591_2026_4765_MOESM10_ESM.xlsx), the 40 and 36 completers, five cases per physician, and the reported accuracy percentages. For consistency, “correct” uses the [study protocol's rubric](https://static-content.springer.com/esm/art%3A10.1038%2Fs41591-026-04765-0/MediaObjects/41591_2026_4765_MOESM1_ESM.pdf), which counts some closely related diagnoses and not just an exact first answer. High confidence is rating 4 or 5.

| Assisted-phase response metric | Internet search (200 responses) | RaDaR plus search (180 responses) |
|---|---:|---:|
| Correct under the study rubric | 56 (28.0%) | 89 (49.4%) |
| High-confidence correct | 39 (19.5%) | 60 (33.3%) |
| High-confidence incorrect | 39 (19.5%) | 60 (33.3%) |
| Correct among high-confidence responses | 39/78 (50.0%) | 60/120 (50.0%) |
| Correct-versus-incorrect confidence ranking, ties count half (ROC AUC) | 0.719 | 0.520 |

The last row measures how often a correct response is rated higher than an incorrect response drawn from the same arm. A value of 0.50 is what an uninformative ordering produces. This is descriptive discrimination, not a probability-calibration estimate or a cluster-adjusted significance test. At the highest rating alone, 7 of 15 control and 20 of 37 AI-assisted responses met the rubric. Raising the threshold reduced the number of high-confidence errors, but did not make rated confidence a strong stand-alone filter in this experiment.

## What the unobserved cases can change

Eighty-four physicians were randomized, eight did not complete the task. Assigning all 40 hypothetical missing case responses, and even allowing the eight physicians to fall in any mix between arms, leaves an AI-minus-control range of **+9.38 to +30.64 percentage points** for the primary rubric's response rate and **+0.42 to +25.95 points** for the high-confidence error rate. These are worst-case accounting bounds rather than confidence intervals or an estimate of what noncompleters would have done. The separate first-listed endpoint could cross zero under this deliberately allocation-agnostic sensitivity analysis.

These are selected vignette responses, with five per physician and some vignettes reused, not independent patient diagnoses. The histogram does not identify within-physician effects, performance in other settings, or patient outcomes. It does not compare RaDaR with other AI-assisted workflows or support clinical advice. A prospective evaluation should measure the accuracy and error burden among responses clinicians would act on, rather than treating confidence as verification.

Run `python3 verify.py 41591_2026_4765_MOESM10_ESM.xlsx` with the linked workbook. The standard-library script reads the aggregate worksheet, checks the AUC by direct pair counting and ROC trapezoids, and enumerates the missing-case bounds. No participant-level data are used or redistributed. Prepared with OpenAI assistance.
