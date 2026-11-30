# Three contradictory statements in the CLOVERS advanced-kidney-disease analysis

**Independent reporting check · November 30, 2026 · Not peer reviewed**

A 2024 post hoc analysis of the CLOVERS sepsis trial reverses the direction of a secondary outcome in its Results prose. It also gives two descriptions of kidney injuries that conflict with the accompanying table. The article and its supplement provide enough information to check all three discrepancies without access to patient records.

| Where the article differs | What the published data support |
| --- | --- |
| **Results, secondary efficacy outcomes:** says the restrictive arm had fewer days without vasopressors by day 28. | Table 2 shows **more**: 19.7 vs. 15.4 days, restrictive vs. liberal. The reported mean difference is **+4.3 days** (95% CI +1.0 to +7.5). The abstract and the first Discussion paragraph agree with the table. |
| **Results, kidney outcomes:** reports 11 events among 58 people in the liberal arm, or 18.6%. | 11/58 rounds to **19.0%**. Supplementary Table S5 gives **11/59 = 18.6%** and lists 59 participants. Its stages sum to 9 + 1 + 1 = 11, and their separately printed percentages fit 59. |
| **Discussion, kidney injuries:** reports 29% vs. 14%. | Table S5 gives **14/48 (29.2%) vs. 11/59 (18.6%)**, restrictive vs. liberal, among participants with advanced chronic kidney disease not already receiving dialysis. The table’s crude gap is **10.52 percentage points**, rather than the 15 points implied by that sentence. |

### Keep the outcomes separate

The day-28 outcome should not be confused with how often vasopressors, drugs used to support blood pressure, were administered during the first 24 hours. Table S2 reports first-day use in 68/92 (73.9%) vs. 52/104 (50.0%), and a mean of 13.8 vs. 7.4 hours **among those who received vasopressors**, again in restrictive-vs.-liberal order. Those outcomes cover a different time window and, for the mean hours, a different denominator. The day-28 comparison does not establish a difference in treatment duration among survivors.

For extracting a published acute-kidney-injury count, the supplement gives the count and denominator above and labels the assessment at seven days. This check cannot establish individual missing-data status or the denominator actually used in a regression. It does not revise the primary endpoint, death before discharge home by day 90, make a new treatment-effect estimate, or recommend a fluid or vasopressor strategy. This subgroup analysis is not a second independent randomized trial.

### Sources and replay

- [Jorda et al., Critical Care 28, 231 (2024), DOI 10.1186/s13054-024-05019-6](https://link.springer.com/article/10.1186/s13054-024-05019-6). See the abstract, Table 2, secondary efficacy and kidney-outcome paragraphs, and Discussion.
- [Publisher PDF](https://link.springer.com/content/pdf/10.1186/s13054-024-05019-6.pdf), pages 6–8, and [publisher supplement](https://static-content.springer.com/esm/art:10.1186%2Fs13054-024-05019-6/MediaObjects/13054_2024_5019_MOESM1_ESM.pdf), Tables S2 and S5.
- [Parent CLOVERS trial](https://doi.org/10.1056/NEJMoa2212663), for the distinction between the primary outcome and other mortality measures.

The publisher HTML and the PDF were checked on November 30, 2026. No correction was located in searches for the title, DOI and relevant terms. This is a reproducibility note, not a journal-issued correction. Prepared with AI assistance. No patient-level data or publisher files are included.

Run `node replay.cjs` in this folder. It checks the arithmetic from transcribed public aggregate values against [the expected results](expected.json).
