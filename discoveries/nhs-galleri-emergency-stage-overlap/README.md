# The overlap between fewer stage IV diagnoses and fewer emergency diagnoses in NHS-Galleri

**In the 12 cancers targeted by the trial’s primary analysis, 53 fewer diagnoses were both stage IV and made through an emergency route. The trial reported 55 fewer stage IV diagnoses in total.** This cross-check shows why the two favorable signals should not be added together or treated as independent corroboration.

The main randomized trial did **not** find fewer combined stage III/IV diagnoses across those 12 cancers. This note does not re-test that endpoint or infer a mortality benefit.

## What the public counts show

The totals come from [Sasieni et al., NEJM, Table 2](https://doi.org/10.1056/NEJMoa2505723) ([author manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC7619610/)). The joint stage-and-route counts come from [Ellis et al., EDCC 2026, Table 1](https://grail.com/wp-content/uploads/2026/10/EDCC-2026_Ellis_Routes-to-Dx_Poster_FINAL.pdf). The trial randomized 71,122 people to the testing arm and 71,128 to the control arm.

| First three rounds, 12 cancers | Test arm | Control | Difference |
|---|---:|---:|---:|
| Stage IV, any route | 342 | 397 | 55 fewer |
| Stage IV and through emergency presentation | 55 | 108 | 53 fewer |
| Stage IV remainder, if the reports are aligned | 287 | 289 | 2 fewer |
| Emergency presentation, any stage | 135 | 188 | 53 fewer |
| Emergency presentation not tabulated as stage IV | 80 | 80 | 0 |
| Either stage IV or emergency presentation, if aligned | 422 | 477 | 55 fewer |

The **80 vs 80** comparison is from the poster alone. It includes any stage not classified as IV, including potentially unknown stage. Across all cancer types the poster likewise reports 61 fewer emergency-route diagnoses, with 63 fewer at stage IV and two more not tabulated as stage IV. An alternative published table that assigns participants their highest recorded stage gives 341 vs 394 for the 12 cancers; pairing those totals with the same emergency counts gives a remainder of 286 vs 286. For the broader basket, pairing the manuscript’s routinely staged types (503 vs 563) with the poster’s stage IV counts across all cancers (68 vs 131) gives 435 vs 432 remaining, using the same caveat.

The decomposition does **not** prove the test specifically prevents emergencies in people who would be diagnosed at stage IV. Diagnosis route is itself affected by screening, and this is a comparison of joint outcomes from the full randomized denominator, not a comparison within a fixed pre-existing subgroup. Earlier diagnostic work-up can be valuable without necessarily preventing later emergency care, metastatic progression or death. The trial's published secondary composite of stage III/IV or fatal cancer across routinely staged types was 1,415 versus 1,359, also not a mortality-alone result.

## Alignment and uncertainty

The authors’ overall emergency counts are identical across the manuscript and the poster (225 vs 286). Both cover three screening rounds, but the two documents do not supply a participant-level crosswalk. The manuscript’s endpoint uses the first eligible event per endpoint, and its route-to-diagnosis figure uses the route of the first cancer in people with multiple diagnoses. The poster describes roughly 12 months of follow-up after each round, while the manuscript reports a median of 17 months after the third round. Accordingly, the subtractions **across documents** are reconstructed margins conditional on comparable windows, routing, and event definitions. They are not a verified person-by-person linkage. The comparisons **within the poster** do not require that assumption.

Under alignment, the count-based risk ratio for the reconstructed stage IV remainder is 0.99, with an approximate unadjusted 95% interval of 0.84–1.17. This is not proof of equivalence. A net crosswalk difference of five events would move the 12-cancer remainder contrast from −2 to somewhere between −7 and +3; a difference of ten moves it to −12 through +8. These are arithmetic sensitivity scenarios, not estimates of crosswalk error. The paper’s time-at-risk incidence ratios and fixed-sequence testing plan are not replaced by these count ratios.

## Reproduce

`python3 replay.py` recreates [the tables](results.txt) with no dependencies beyond Python. To verify the counts directly against the source documents, also install curl and Poppler's pdftotext:

```sh
curl -fLsS 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=7619610' -o article.xml
curl -fLsS 'https://grail.com/wp-content/uploads/2026/10/EDCC-2026_Ellis_Routes-to-Dx_Poster_FINAL.pdf' -o poster.pdf
python3 replay.py --verify article.xml poster.pdf
```

Source fingerprints used in this check are in [sources.txt](sources.txt); the XML envelope may change without changing the counts. No participant-level or nonpublic data were used. AI-assisted aggregate-data analysis, not externally peer reviewed.
