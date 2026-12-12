# Can-Prevent-Lung: three public records describe different primary tests

**Finding.** Before the next Can-Prevent-Lung readout can be interpreted, readers need to know which test was used. The December 2026 article, its attached version-09 protocol and the dated ClinicalTrials.gov record do not describe the same primary analysis. The distinction changes what counts as a success and who is included. None of these public records establishes that canakinumab prevents lung cancer.

## The public versions

| Source | What it says |
|---|---|
| [Hu et al., Nature Medicine, Methods](https://doi.org/10.1038/s41591-026-04780-1), Dec. 10, 2026 | The first 15 participants had no qualifying partial response, meeting the original futility rule. The article describes a switch to nonprogression using modified RECIST and says planned sample size remained unchanged after describing 45 evaluable, 50 planned. Its methods define growth by the sum of longest diameters, alongside other progression triggers. |
| [Attached protocol v09](https://static-content.springer.com/esm/art%3A10.1038%2Fs41591-026-04780-1/MediaObjects/41591_2026_4780_MOESM1_ESM.pdf), dated Feb. 19, 2025, Table 1 and §8.1 | The amended primary test is 12-month **volumetric** nonprogression. It uses a 20% increase in total target-lesion volume as one progression trigger. The primary hypothesis is tested on 35 evaluable newly enrolled participants, not the initial 15. It plans 40 new recruits, 55 total, and specifies a changed treatment schedule. |
| [ClinicalTrials.gov registry API](https://clinicaltrials.gov/api/v2/studies/NCT04789681), record updated Dec. 4, 2026 | This snapshot still lists **regression** at seven months, 50 estimated participants and the original treatment schedule. |
| [National Cancer Institute listing](https://www.cancer.gov/research/participate/clinical-trials-search/v?id=NCI-2020-11724&r=1) | This listing agrees with v09 on 12-month nonprogression as the primary objective and describes the longer treatment schedule; it does not establish the analysis that will actually be run. |

The study identifiers agree across the records. The protocol offers an important safeguard against reusing promising interim data: it describes the amended hypothesis test in a new group. We're comparing public records, not alleging that the study was conducted or analyzed incorrectly. We did not determine whether there is a later signed protocol or statistical analysis plan.

## Why the differences matter

**A 20% change in diameter and a 20% change in volume are not interchangeable.** For a single nodule growing proportionally in all dimensions, a 20% diameter rise is a 72.8% volume rise; a 20% volume rise is a 6.27% diameter rise. With multiple nodules, either measure can cross 20% while the other stays below it. For example, two idealized spherical nodules starting at 3 and 15 mm can grow to 7 and 15 mm (22.2% higher summed diameters, 9.3% higher summed volume), or to 3 and 16 mm (5.6% and 21.2%). These are synthetic examples of the growth component only: the actual definitions also consider new lesions and differ in which lesions qualify. No participants were reclassified.

**The reference rate is consequential even if the plan is settled.** The appendix lists a 65% comparison rate and an 85% target at 35 evaluable patients. A reconstructed one-sided exact binomial test at the 5% level requires 28 of 35 nonprogressors, with 4.19% null rejection and 85.62% power at the stated target. It would pass 13.26% or 32.23% of the time if the true comparable untreated rate were instead 70% or 75% and treatment had no effect. Those rates are explicit sensitivity scenarios, not estimates of untreated disease. The calculation does not verify the unpublished final decision rule or establish a comparable control population. For illustration, a comparable all-enrolled analysis of 40 would require 32; with exactly 28 successes among 35 assessed, four of the five missing would need to be successes to pass that alternative test. That is not the published protocol's missing-data rule.

The first 15 participants were observed without randomization or a concurrent control. A later positive scan-based signal would still not show a reduction in invasive cancer. A useful final report would identify the dated analysis plan, clarify diameter versus volume, give the after-amendment participant flow and missing outcomes, and report invasive cancer separately.

## Replay

Run `python design-check.py` (standard library only) to independently reproduce the finite binomial and geometry checks. Compare with [replay.txt](replay.txt). The article and dated source documents are linked rather than redistributed. Supplement PDF SHA-256: `95bec72145413623e71c35741a0b43e0bfe6337de9b487b49c3375f9c22ab713`. Registry API response SHA-256 as retrieved Dec. 12, 2026: `7a594499f905842a94cd59ef005d7e42fd1ba26741a34ac22cd2097095e5264a`; the live record can change.

This is an AI-assisted analysis of public trial design, not externally peer reviewed or medical advice.
