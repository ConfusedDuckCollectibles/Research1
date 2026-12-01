# What the CHALLENGE colon cancer trial counted

**Reporting audit · December 1, 2026 · Not peer reviewed**

Two public summaries from the American Society of Clinical Oncology (ASCO) describe **93 versus 131** participants as having their cancer return. Those are the numbers for the trial’s **combined outcome**, which also counted a new cancer or death. For colon cancer recurrence, the trial paper reports **65 versus 81**.

| Outcome | Structured exercise program (445 assigned) | Health education (444 assigned) | Difference in recorded counts |
| --- | ---: | ---: | ---: |
| Recurrence, a new cancer, or death | 93 | 131 | 38 |
| Colon cancer recurrence | 65 | 81 | 16 |

The difference in recorded proportions is 8.61 percentage points for the combined outcome versus 3.64 for recurrence. These are simple counts divided by numbers randomized, **not** fixed-time risks, recurrence-specific hazard ratios, or estimates adjusted for follow-up. The follow-up reported by the trial had a median of 7.9 years. The simple difference in counts is 22 patients larger when the combined outcome is used. The rows are not interchangeable.

### Where the two labels appear

- [ASCO patient summary](https://www.asco.org/practice-patients/patient-resources/breaking-cancer-news-patients/asco-annual-meeting/challenge): its results paragraph uses 93 and 131 for cancer returning.
- [ASCO press release](https://www.asco.org/about-asco/press-center/news-releases/movement-medicine-structured-exercise-program-challenge): its results bullet likewise uses those counts for recurrence.
- The [researchers’ ASCO abstract](https://doi.org/10.1200/JCO.2025.43.17_suppl.LBA3510) correctly labels 93 and 131 as disease-free survival events. [Table 3 of the trial report](https://www.icm.unicancer.fr/sites/default/files/resources/Docs%20%C3%A0%20t%C3%A9l%C3%A9charger/Publication%202025%20CHALLENGE.pdf#page=10) provides both counts separately, and [the abstract in NEJM](https://doi.org/10.1056/NEJMoa2502760) defines the combined outcome. A [prior clinical editorial](https://doi.org/10.1016/j.esmoop.2026.108601) already distinguished the components. This audit documents the mismatch between that distinction and the two public ASCO summaries.

The published hazard ratio of **0.72** (95% CI 0.55–0.94) and five-year disease-free survival of **80.3% versus 73.9%** apply to the trial’s **combined outcome**. This audit does not change either result or isolate the effects of exercise from coaching and other elements of the program. It does not analyze person-level data or make a treatment recommendation.

To check the descriptive arithmetic, run `node replay.cjs`. The script uses only the four published event counts and the two group sizes. The public statements and trial definitions can be checked by following the sources above. This audit was prepared with AI assistance.
