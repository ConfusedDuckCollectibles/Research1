# Venus resurfacing: checking the rates against the authors’ workbook

A 2026 study’s abstract puts resurfacing around Venus’s coronae in the **hundreds of square kilometers per year**. The authors’ own calculation instead gives **about 0.15–0.36 square kilometers per year** for the two plains scenarios and about 0.29 for its global scenario. The workbook also shows that the paper transposes the two plains area rates and divides its lava-volume rates by an extra factor of ten.

| Scenario | Geological setting age | Area rate in article body (km²/yr) | Area rate in workbook (km²/yr) | Corrected volume rate under stated assumptions (km³/yr) |
|---|---:|---:|---:|---:|
| Younger lobate plains | 345 Myr | 0.15 | 0.3602 | 0.3134 |
| Older regional plains | 832.5 Myr | 0.36 | 0.1493 | 0.1299 |
| Global scenario | 750 Myr | 0.29 | 0.2932 | 0.2551 |

**Area rates.** Both plains scenarios use the same approximately 124.3 million km² footprint. Dividing by 345 million years gives 0.3602 km²/yr; using 832.5 million years gives 0.1493. The article body attaches the rounded values to the opposite ages, whereas the workbook labels them consistently. The method divides by the age of the *geological setting*, not the shorter age inferred for the volcano-poor region. The abstract’s lower implied scale of 100 km²/yr is already more than 270 times the largest of these estimates.

**Volume rates.** In `Resurfacing Ages`, cells J2/J3/J6 multiply area by the stated 0.87 km thickness, and K divides by the setting age in million years. K is therefore in km³ per million years. The L formulas divide by 10,000,000 to reach km³/yr, while the area conversion in N correctly uses 1,000,000. Using 1,000,000 for both gives the values above. This check preserves the authors’ thickness assumption rather than treating it as a measured flow thickness.

These are internal reporting and unit-conversion checks, not a new measured resurfacing or eruption rate. They do not change the paper’s mapped volcano-poor pattern or settle how Venus has resurfaced over time.

Sources: [Montiel & De Toffoli (2026), abstract and §4](https://doi.org/10.1029/2025JE009632), [published PDF, pp. 12–13](https://agupubs.onlinelibrary.wiley.com/doi/epdf/10.1029/2025JE009632), and [authors’ Zenodo v2 dataset](https://doi.org/10.5281/zenodo.19678240), workbook `SupplementaryData1.xlsx`, sheet `Resurfacing Ages`, rows 2, 3 and 6; workbook MD5 `37cd19aae2f8844a4834cbcc31975075`. Cached values and formulas were checked both with a spreadsheet reader and by reading the underlying worksheet XML. A focused search did not find a correction. No workbook, figures or authors’ code are redistributed. AI-assisted reproducibility note, not peer reviewed.

Reproduce with `node replay.cjs`; [expected output](expected.json).
