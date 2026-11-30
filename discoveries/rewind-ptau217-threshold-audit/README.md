# Which blood-test cutoff defined the REWIND subgroup?

The abstract of a 2026 analysis of the REWIND trial gives a blood-test cutoff **100 times higher** than the one reported in its methods and results. The paper's own participant counts rule out the abstract's cutoff as a description of that same group. This is a reproducibility check of the published report, not a reanalysis of the trial.

## What to read

[Wilson et al., *Alzheimer’s & Dementia*, DOI 10.1002/alz.71391](https://alz-journals.onlinelibrary.wiley.com/doi/full/10.1002/alz.71391) gives **baseline plasma p-tau217 ≥0.25 pg/mL** in Methods §2.3.1, Table 1, Results §3.3 and Figure 5. Table 1 reports 1,063 in the dulaglutide arm and 1,042 in the placebo arm, or **2,105 of 7,368** in the high subgroup. The formatted [university-hosted copy](https://scholarworks.indianapolis.iu.edu/server/api/core/bitstreams/8588e479-4e65-4978-bc51-4befd66c316c/content) preserves the same values. An [earlier REWIND report by the study team (ROC10)](https://www.ctad-alzheimer.com/files/medias/documents/CTAD21%20Oral%20communications.pdf) also uses 0.25 pg/mL for its p-tau217 split in a biomarker analysis.

| Location in the article | Printed concentration | Converted to pg/mL | Ratio to the methods value |
| --- | ---: | ---: | ---: |
| Methods and Figure 5 | 0.25 pg/mL | 0.25 | 1 |
| Abstract, Results | 25 pg/mL | 25 | 100 |
| Highlights | 0.25 mg/dL | 2,500,000 | 10,000,000 |
| Figure 2 caption, low side of the NfL comparison | 0.25 pg/dL | 0.0025 | 1/100 |

Figure 2 uses pg/mL on the high side of that same split, and the adjacent body text uses pg/mL on both sides. The Highlights also misname the endpoint: SCI is **substantive** cognitive impairment, based on cognitive test scores, not *subjective* cognitive impairment. The publisher page and archived PDF both show the discrepancies. We did not find an indexed correction in the searches performed November 30, 2026.

## A check that does not require private data

Table 1 gives a baseline third quartile of 0.26 pg/mL. Both the abstract and Highlights values, read literally, are well above that quartile even allowing for rounding. With ordinary unweighted empirical quartiles, at most about a quarter of the 7,368 participants could meet either literal high threshold. Allow even one extra observation beyond the upper quarter: the cap is **1,843**, still **262 fewer** than the reported 2,105. This rules out either literal threshold reproducing the stated group; it does not estimate the number who actually exceeded 25 pg/mL. This count argument is not used for the Figure 2 conditional subgroup.

Run `node replay.cjs` and compare with [expected.json](expected.json). The script uses only published summary values and exact integer arithmetic for the conversions and count check. No patient-level data or author code is included.

## What this does not change

At the supported threshold, the authors report a subgroup hazard ratio of 0.78 (95% CI 0.65–0.93) for a cognitive-test endpoint in this exploratory analysis. A within-subgroup estimate does not show that the threshold reliably predicts a different treatment effect from that in people below it. It is not a result about adjudicated dementia, a clinical decision threshold, or proof that dulaglutide prevents Alzheimer’s. This AI-assisted Research1 note has not been peer reviewed and is not an official journal correction.
