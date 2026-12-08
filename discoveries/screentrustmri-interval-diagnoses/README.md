# ScreenTrustMRI: what changed over 27 months?

**Independent aggregate-data audit, 8 December 2026. Not externally peer reviewed.** The Swedish randomized trial found a substantial reduction in its prespecified endpoint after offering supplemental MRI to women selected as high risk by AI. The trial tables show that **13 of the 14 events separating the randomized groups were interval diagnoses**. Restoring the cancers detected at the first MRI also reverses the direction of the *count of diagnoses*, not the direction of the trial's early-detection result.

## The timing endpoint

The [2026 Lancet trial](https://doi.org/10.1016/S0140-6736(26)01728-9) randomized 663 women to an MRI offer and 652 to no MRI after a negative screening mammogram. The [protocol, appendix 1](https://ars.els-cdn.com/content/image/1-s2.0-S0140673626017289-mmc1.pdf) defines the endpoint after initial screening/work-up; the trial excluded 36 women diagnosed by their first supplemental MRI. [Appendix 2, Table S4](https://ars.els-cdn.com/content/image/1-s2.0-S0140673626017289-mmc2.pdf) provides the counts:

| Diagnoses after initial work-up | MRI offer | No MRI |
| --- | ---: | ---: |
| Any qualifying early-detection failure | 3 | 17 |
| Interval cancer, whether or not also large or node-positive | 2 | 15 |
| A qualifying event **outside** the interval category | 1 | 2 |

The last row is union minus interval in each arm, so it does not require assuming no overlap. It decomposes observed counts; it does not identify a separate causal mechanism. Even with the original randomized denominators, the same endpoint numerators give **4.5 versus 26.1 per 1,000**, and the interval diagnoses alone give **3.0 versus 23.0 per 1,000**. The smaller analysis denominator does not drive the trial's result. The distinction is that identifying a cancer on the first MRI removes it from the later endpoint by design.

For all diagnosed breast cancers, appendix Tables S1 and S4 give **11 versus 40** after initial work-up. Putting the 36 initial MRI detections back gives **47/663 versus 40/652** (70.9 versus 61.3 per 1,000; difference +9.5, unadjusted Newcombe 95% interval −17.7 to +36.8 per 1,000). This is an all-diagnosis count through 27 months, not underlying cancer incidence. It does not separate earlier diagnosis from overdiagnosis, or measure deaths.

A different question is whether counting large or node-positive cancers **regardless of when they were found** changes the comparison. Appendix Table S4 bounds the control union of those two features at **9–11** (the overlap is unreported), and gives one after baseline in the MRI arm. The [2024 report on the baseline scans, Table 4](https://doi.org/10.1038/s41591-024-03093-5) already reports three cases with nodal metastases; it does not give the exact count meeting the trial's invasive-size-or-nodes criterion. If nine of the 36 index diagnoses qualified, the comparison would be 10/663 against 9–11/652. This is a sensitivity calculation, not an estimate of nine. A count by case and criterion is needed for an exact comparison across the whole window.

## A denominator check on the MRI performance table

Table S2 gives 559 MRI recipients, 95 recalled, 36 diagnosed at the index MRI and 10 additional diagnoses during follow-up. Its four printed categories sum to **563**, not 559 (36 + 59 + 10 + 458). The published metrics therefore do not all come from one mutually exclusive table using 27-month diagnosis as the outcome and index recall as the test. The 36/95 *index-diagnosis yield among those recalled* remains a different, valid quantity.

If the printed 458 truly means **not recalled and no diagnosis through follow-up**, the other margins force four of the ten later diagnoses to have already been recalled. Under that reading alone, the internally consistent recall-by-27-month-diagnosis cells are 40 true positive, 55 false positive, six false negative and 458 true negative. Recall sensitivity is then 40/46 (87.0%), rather than the 36/46 (78.3%) fraction diagnosed at index. This is a conditional reconstruction, **not** a claim to know the four participants' classifications. If the 458 cell is erroneous or refers to another time window, the cross-tab cannot be recovered without an explicit overlap count. Neither interpretation changes the randomized endpoint reported above.

## Replay and scope

Run `python3 replay.py` with Python 3, internet access and Poppler's `pdftotext`; pass a local directory containing `appendix.pdf` and `baseline.xml` to skip downloads. The script pins both public inputs by SHA-256 and re-extracts aggregate counts. `results.txt` records the replay. A separate PDF parser, exact fractional arithmetic, and independent enumeration of overlap cells matched the key deductions (see `verify.py`; PyMuPDF optional). No participant data or third-party PDFs are included. This AI-assisted analysis uses public reports and is not medical advice. The trial did not randomize different AI or density-based selection methods, and these data do not establish a mortality effect.
