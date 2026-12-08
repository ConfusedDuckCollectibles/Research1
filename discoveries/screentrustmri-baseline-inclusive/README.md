# ScreenTrustMRI: an earlier diagnosis is not a cancer prevented

**Result.** The published screening trial showed fewer failures to detect cancer early after the initial workup. Its public aggregate tables do not show that adding MRI lowered the number of cancers diagnosed overall, or established fewer diagnoses with large invasive tumors or involved lymph nodes once the initial workup is counted. The distinction matters when reading “fewer missed cancers” as “fewer advanced cancers.”

## Sources and analysis populations

* Salim et al., [The Lancet, 30 November 2026](https://doi.org/10.1016/S0140-6736(26)01728-9), [abstract](https://pubmed.ncbi.nlm.nih.gov/43112877/) and [results supplement](https://ars.els-cdn.com/content/image/1-s2.0-S0140673626017289-mmc2.pdf), Tables S1–S4. Results-supplement SHA-256: `7c32c7d4816c6717341dce5946f73926605a676e1338ea879de469c95a913554`.
* Salim et al., [Nature Medicine, 2024](https://doi.org/10.1038/s41591-024-03093-5), the same trial's baseline MRI diagnostic report, Table 4. There were 36 baseline detections, and three had node metastases on the reported pathology workup. This is the count after surgical assessment, not the prior biopsy count of two.
* [Registered protocol and statistical analysis plan](https://cdn.clinicaltrials.gov/large-docs/94/NCT04832594/Prot_SAP_001.pdf). The initial-workup exclusion was part of the follow-up endpoint definition, not unaccounted loss to follow-up.

The randomized comparison assigned 663 women to additional MRI and 652 to no additional MRI. The prespecified post-workup endpoint excludes the 36 baseline MRI detections on purpose, leaving 627 and 652. Adding the 36 back serves a **different** question: what was diagnosed from initial workup through 27 months? It is not a correction of the trial's primary endpoint.

| Observed diagnosis counts | Assigned MRI | Assigned no MRI | Difference per 1,000 |
|---|---:|---:|---:|
| Prespecified post-workup composite | 3 / 627 | 17 / 652 | −21.29 |
| Any diagnosis after initial workup | 11 / 627 | 40 / 652 | −43.81 |
| Any diagnosis, initial workup included | 47 / 663 | 40 / 652 | +9.54 |
| Interval diagnosis after initial workup, per randomized | 2 / 663 | 15 / 652 | −19.99 |
| Reported node-positive diagnosis, initial workup included, using S4 | 4 / 663 | 2 / 652 | +2.97 |

The all-diagnosis difference including the initial workup has a Newcombe 95% interval from −17.67 to +36.82 per 1,000, so the direction is not established. Fewer post-workup interval diagnoses are consistent with moving some detections earlier; the short window cannot establish whether any excess diagnosis represents overdiagnosis, persistent differences in ascertainment, or lead time. Neither mortality nor breast-cancer incidence is inferred here.

## Keep anatomical extent separate from the timing of diagnosis

Table S4's mutually overlapping indicators are interval diagnosis, size over 15 mm, and lymph-node metastasis. The union is the published primary endpoint. For the MRI group, the three component counts are 2, 0, and 1, with a union of 3: two cases qualify only because of interval timing, and one because of anatomical extent. For no MRI, the component counts are 15, 9, and 2, with a union of 17. The exact nonnegative three-set allocations give **9–11** cases with size or node involvement and **6–8** qualifying only on interval timing. We did not reconstruct any individual records.

At least three baseline MRI detections meet the node criterion. Adding those to the one nonoverlapping follow-up event gives **at least four** cases with either anatomical criterion under the S4 coding. Even the most MRI-favorable compatible contrast, **4/663 versus 11/652**, has two-sided Fisher p=0.0730 and a 95% score-based difference interval from −24.43 to +1.12 per 1,000. This calculation makes no assumption about the few published summary quantiles for baseline tumor diameters. Any additional baseline cases that already meet the size criterion move the comparison toward a smaller reduction or the opposite direction. A null result at the anatomical endpoint is not proven; the exact baseline size-or-node overlap and the definitive arm-level contrast are not reported in those tables.

Table S3 describes tumor characteristics under a different table label and gives different size and nodal counts from S4. It is not used to recode the prespecified components. Substituting its four control nodal diagnoses for S4's two as a numerical sensitivity check yields 4/663 versus 4/652, rather than establishing a nodal benefit either way.

## Replay

Run `python3 audit.py` (Python standard library). Its exact hypergeometric tests were also checked with SciPy. Confidence intervals above use the unpooled Wilson/Newcombe method; these arithmetic sensitivity checks are not a replacement for the authors' model or a clinical recommendation. No private data were accessed. This AI-assisted aggregate analysis has not been externally peer reviewed.
