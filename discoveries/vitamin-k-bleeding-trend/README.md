# Falling vitamin K uptake explains little of the rise in recorded infant bleeding

**In a US hospital cohort, the changing share of infants with no recorded newborn vitamin K accounts for about 5% of the 2017–2025 rise in recorded bleeding, when the two groups' bleeding rates are held fixed.** Either endpoint's rates can be used for the calculation; the result is below 7% in both cases, including rounding uncertainty. A separate count check shows at least 62% of the overall rise involved infants whose bleeding was already recorded during the birth hospitalization.

This is an accounting result, not a causal estimate. It does not weaken the evidence that newborn vitamin K prevents vitamin K deficiency bleeding, and it does not identify the cause of the rest of the trend. [CDC background on vitamin K deficiency bleeding](https://www.cdc.gov/vitamin-k-deficiency/about/index.html).

## What the study measured

[Scott and colleagues, JAMA doi:10.1001/jama.2026.21764](https://jamanetwork.com/journals/jama/fullarticle/2856300), Figure 2 and Table 2, reported a retrospective cohort of 5.24 million births. Their broad composite combines several bleeding diagnosis codes through six months, not only confirmed vitamin K deficiency bleeding. The exposure was no record of intramuscular vitamin K during the birth admission, not verified parental refusal. The design did not measure oral supplementation. The annual sample sizes, 509,890 and 604,296 (2017 and 2025), are obtained independently from the sex totals in supplement eTable 3.

| Published measure | 2017 | 2025 |
|---|---:|---:|
| No recorded newborn intramuscular vitamin K | 3.1% | 6.8% |
| Recorded bleeding per 10,000, among those with no recorded vitamin K | 225.3 | 394.0 |
| Recorded bleeding per 10,000, among those with recorded vitamin K | 136.6 | 221.8 |
| Reconstructed overall rate per 10,000 | 139.35 | 233.51 |

The overall rate is the share-weighted average of the two group rates. Applying the increase in nonreceipt share to the **2017** rate gap accounts for 3.28 of the 94.16 additional infants with a recorded bleed per 10,000 births (3.49%). Applying it to the **2025** gap instead accounts for 6.37 per 10,000 (6.77%). Splitting the interaction evenly between share and rates yields 5.13%; on that decomposition the rising rate among infants with recorded vitamin K accounts for 80.98 additional affected infants per 10,000, and the rising rate among infants without a record accounts for 8.35. These are changes within recorded exposure categories, not the effects of giving the shot and not evidence of changing prophylactic efficacy.

The upper share stays below 7% across all rounding-compatible values. With every other input fixed, the share is a linear-fractional function of the remaining input and its denominator is positive. Its extrema thus occur at endpoints of each rounding interval, so a corner check covers the full box. Whole-count reconstruction independently imposes the two endpoints' total births and the possible integer event counts in each exposure group. The published values do not specify the unrounded strata, so this uses all compatible tables, not guessed exact counts.

## A bound on when the added bleeding was recorded

Table 2 counts an infant once in the six-month total even if they have a bleeding code both before and after discharge. Subtracting the birth-hospitalization counts from the six-month totals gives 173 infants in the no-record group and 1,960 in the recorded group who had a bleeding code **only** after discharge. These 2,133 cases were pooled across the entire study. Even if every one were concentrated in 2025 and there were none in 2017, the rise in the postdischarge-only rate would be at most 35.30 per 10,000 births. Thus over 62% of the 2017–2025 rise had to be concentrated in the category with a birth-stay bleeding code, including infants who also had later codes. This is a lower bound, not an estimate of the exact share or of the biological time of onset.

A changing mix of infants or birth volume across included hospitals, changing diagnosis and documentation practices, and other changes could all contribute to the within-group trends. The study selected hospital proxies contributing across all years, so this analysis does not presume that new hospitals joined the analytic sample. The next test would stratify by hospital, diagnosis code and timing with stable capture and comparable birth cohorts. It would require data that the public annual aggregates do not report.

Run `python3 check.py` to reproduce two endpoint reweighting paths, the symmetric split, the exact rounding and whole-count checks, and the timing bound. No individual records were used. Prepared with AI assistance; independent descriptive analysis, not externally peer reviewed.
