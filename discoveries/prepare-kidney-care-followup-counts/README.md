# Two different follow-up counts in Prepare for Kidney Care

**Finding:** Two tables in the [Prepare for Kidney Care trial supplement](https://ars.els-cdn.com/content/image/1-s2.0-S0140673626018180-mmc1.pdf) both say that they count zero quality-of-life scores after death, but report **7,166 versus 5,022 patient-visit records** across the same 23 post-baseline visit times. At 92 months the outcome table counts **293** records, all after death, while the completion table counts **10**. These are repeated visit records, not different participants or newly recorded deaths. Which records went into the adjusted secondary model is not recoverable from the public aggregates.

The [first randomized trial of these two preparation pathways](https://doi.org/10.1016/S0140-6736(26)01818-0) enrolled 445 older people living with kidney failure and compared preparing for responsive management with preparing for dialysis. It did **not** randomize whether or when individual patients actually started dialysis. The separate primary measure of cumulative quality-adjusted survival did not establish either pathway's superiority. It was not an equivalence trial.

## What can be checked from the tables

Table S13 pages 45–46 reports a number observed after assigning zero following death and a separate number with a score while alive. Table S18 page 51 reports completion counts, also explicitly including scores assigned at death. The analysis-plan example in the same supplement includes patients who have died in both the numerator and denominator of its proposed completion table.

| Time | S13, including post-death zeros | S18 completion | S13 with living respondents |
|---|---:|---:|---:|
| 12 months | 353 | 353 | 268 |
| 36 months | 303 | 264 | 80 |
| 60 months | 297 | 205 | 24 |
| 84 months | 295 | 44 | 4 |
| 88 months | 293 | 21 | 0 |
| 92 months | 293 | 10 | 0 |
| Total, 4–92 months | 7,166 | 5,022 | 2,107 |

S13's 2,144 additional rows split into 1,196 for responsive management and 948 for dialysis preparation. In 39 of 46 arm-by-visit cells S13 has more rows than S18; in none does it have fewer. At the last two visits S13 records no living responses, so its entries at those visits are entirely the assigned zeros. Two independent extractions, using PDF reading order and on-page coordinates, gave the same counts.

## What changes if only the denominator changes?

One transparent check keeps the published counts and mean scores for the living responses fixed and changes only the denominator. For each group and visit, the raw mean under this illustration is the reported mean among living respondents times their count, divided by the chosen total including zeros. This asks what would happen **if** the difference between the tables arose solely from the inclusion of extra zero records. It does not assume the tables actually contain the same people or records.

At month 60 the responsive-minus-dialysis-preparation contrast is −0.00420 with S13 totals and +0.00043 with S18 totals; at month 84 it is −0.00014 and +0.00156. These sign changes are numerically tiny, with only 24 and 4 living responses respectively. Giving each of the 23 visits equal weight yields −0.01545 and −0.01513, nearly identical. Neither calculation reproduces the trial's adjusted model, which uses individual repeated measurements and covariates. This is a denominator accounting check, not evidence of a change in treatment effect.

The authors' primary analysis integrated quality while alive over observed follow-up and assigned zero after death. Appending additional zeros after an already observed death cannot, by itself, add to that person's cumulative quality-adjusted survival. The public tables therefore give **no basis to overturn the primary finding**. The useful follow-up is to release model-row counts by arm and visit, distinguish observed living scores, scheduled missing scores, in-window assigned zeros and zeros beyond each person's observation window, and show the adjusted secondary model with the same observation cutoff applied in both arms. Why this distinction matters for the question a trial answers is discussed in [Pham et al.](https://doi.org/10.1177/17407745251360645).

## Reproduce

```sh
curl -fL https://ars.els-cdn.com/content/image/1-s2.0-S0140673626018180-mmc1.pdf -o appendix.pdf
python check.py appendix.pdf           # Requires pdftotext from Poppler
python crosscheck.py appendix.pdf      # Independent count check, requires PyMuPDF
```

Only published aggregate counts and means were used. The appendix itself is not redistributed. AI-assisted analysis, not externally peer reviewed, and not clinical guidance.
