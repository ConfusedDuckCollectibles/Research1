# Three checks on the HOST-EXAM 10-year supplement

**The HOST-EXAM supplement prints 260 late thrombotic events for aspirin in one table, but the corresponding figure gives 360.** The 100-event discrepancy reverses the crude direction if someone extracts the table literally. Two other issues prevent exact reconstruction from the supplemental graphics alone. None changes the primary published 10-year result.

HOST-EXAM followed 5,438 people who had previously had a coronary stent and completed their first course of two antiplatelet drugs without an adverse event. This audit compares publicly reported summaries, not individual records. It is not a treatment recommendation.

## What to use when extracting the late results

| Source | What is printed | What cross-checks |
| --- | --- | --- |
| Supplement Table S4, late thrombotic endpoint | Clopidogrel 319, aspirin 260 | Figure S2 prints 319 and **360**. The investigators' full-period count of 506 aspirin events minus 146 early events also gives 360; the clopidogrel counts reconcile as 418 − 99 = 319. |
| Supplement Figure S1, year-two clopidogrel risk set | **2,652**, after 2,625 at year one | The investigators' intention-to-treat conference figure gives **2,552**. In a fixed cohort, the risk set cannot increase. Starting at 2,710, the figure's 152 early events also rule out 2,652. |
| Supplement Figure S2, end of plotted late curves | Labels: aspirin **15.5%**, clopidogrel **14.1%** | Their drawn heights are about **16.9%** and **15.5%**, respectively, when read against the displayed vertical ticks near year 10. Both are about 1.4 percentage points above their labels. Extracting the embedded image and separately rasterizing the published PDF agree to within 0.12 percentage points. These are measurements of the graphic, not revised event risks. |

Using the figure's year-two thrombotic risk sets (2,554 aspirin and 2,575 clopidogrel), the crude late recorded-count difference is **+1.71 percentage points** (aspirin minus clopidogrel) with 360; the literal table yields **−2.21 points**. Those fractions are not time-to-event estimates. Figure S2's reported post-trial hazard ratio is **0.87 (95% CI 0.75–1.02)**. Use the stated estimates rather than treating a digitized height from this figure as an exact estimate for each arm. We did not recreate the patient-level hazard ratios or locate the cause of the plotting discrepancy.

## What the trial does and does not establish

- The original 10-year result is **25.4% vs 28.5%** on its primary composite, which includes death, heart attack, stroke, acute coronary syndrome readmission, or major bleeding. The published separate hard composite of death, heart attack, or stroke is **19.1% vs 20.3%**, HR **0.92 (95% CI 0.82–1.04)**. The original two-year hazard ratio on the broader composite was 0.73 (0.60–0.90) in Figure S1; the post-trial estimate was 0.91 (0.80–1.03). A weaker or less precise later estimate is not itself a formal test that the effect wore off, and post-trial treatment switching prevents interpreting it as a new randomized comparison of staying on each drug.
- The reported counts give **163 vs 216** people with a recorded broad composite event and no recorded hard-composite event, if the two reported totals use the same observation windows. This does not identify readmission alone: these people may have had major bleeding, readmission, or both. Under those same windows, the sharp count bounds for the broader composite *without readmission* are 483–616 vs 523–713. Either direction is compatible with the counts (crude aspirin-minus-clopidogrel difference **−3.56 to +8.31 points**). The uncertainty comes from unknown overlap, not a claim that the randomized effect reversed or that the KM estimate lies in these bounds.
- The independent [SMART-CHOICE 3 randomized trial](https://pubmed.ncbi.nlm.nih.gov/40174599/) reports a favorable hard composite over much shorter follow-up in a higher-risk group. It neither corrects HOST-EXAM's figures nor independently establishes a 10-year effect.

## Reproduce

Run `bash run.sh` with Python 3, NumPy, Pillow, PyMuPDF, curl, and Poppler (`pdftotext`, `pdftoppm`). Tesseract is optional for extracting the printed labels from the raster panels. The code verifies source checksums, compares both image measurements, and calculates bounds from recorded event counts. It does not redistribute figures, and it does not use patient-level data. This is an AI-assisted reproducibility note, not externally peer reviewed.

- [Primary Lancet report](https://doi.org/10.1016/S0140-6736(26)00422-8).
- [Publisher supplement](https://ars.els-cdn.com/content/image/1-s2.0-S0140673626004228-mmc1.pdf), Table S4 and Figures S1, S2, S16.
- [Investigators’ ACC.26 results presentation](https://clinicaltrialresults.org/wp-content/uploads/2026/03/Kim-HS.pdf#page=14), intention-to-treat figures and reported full-period counts.
