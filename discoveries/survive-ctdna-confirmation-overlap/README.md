# SURVIVE: how many confirmed relapses followed a ctDNA-only signal?

**The first public SURVIVE biomarker table is consistent with anywhere from 1 to 25 of its 28 confirmed metastatic diagnoses occurring in people who tested positive only for circulating tumor DNA (ctDNA).** It reports 26 people with ctDNA-only positivity, but does not report their overlap with confirmed diagnoses. Using the published breast-cancer subtypes sharpens the mathematically possible range from 0–26 to 1–25. These are exact compatibility bounds for the reported group, not statistical confidence limits or an estimate of how many diagnoses ctDNA caused.

## What the published counts establish

The [December 2026 SABCS investigator abstract, P5-7-26, Table 1](https://sabcs.org/events/2026/poster-session-5-2/) summarizes 473 participants in the intensified-surveillance arm. Some reached at least 12 months; specified early exits after a positive result were also included. It reports 56 participants with at least one positive marker, 17 confirmed metastatic diagnoses after the first positive result and 11 after consecutive positive results. We treat the two timing rows as disjoint, as their definitions imply. The other five participants not listed in the three subtype columns add no positive results or confirmed diagnoses to the table totals.

| Subtype | Positive only by ctDNA | Positive by another pattern | Confirmed metastasis after first or consecutive positives | Possible confirmed cases in the ctDNA-only group |
|---|---:|---:|---:|---:|
| HR-positive/HER2-negative | 14 | 16 | 13 | 0–13 |
| HER2-positive | 6 | 5 | 6 | 1–6 |
| Triple-negative | 6 | 9 | 9 | 0–6 |
| **Total** | **26** | **30** | **28** | **1–25** |

The informative constraint is in the HER2-positive group: five people had a non-ctDNA-only positive pattern, so they cannot account for all six confirmed cases there. At the other end, at most 13 of the 14 HR-positive/HER2-negative participants with ctDNA-only positivity could be among that subtype's 13 confirmations. Even though six HER2-positive patients were ctDNA-only and six had confirmed metastases, those counts alone do not mean they were the same six.

For each subtype, if a people had ctDNA-only positives, b had other positive patterns, and m had confirmed metastasis, the overlap is between max(0, m−b) and min(a,m). The replay enumerates positive-marker categories and the two confirmation times jointly, exhibits feasible tables at both endpoints, and verifies that every integer in between is attainable. At the low and high endpoints, the number with a reported confirmed diagnosis among the 26 ctDNA-only positives is about 4% to 96%. Those percentages are not a diagnostic predictive-value estimate: follow-up, assay availability, and verification are incomplete or asynchronous.

The abstract also reports 27 early study ends following confirmed metastasis before month 12. This is a differently worded group from Table 1's 28 confirmations. No inconsistency is assumed. As a sensitivity check only, if one of the 28 table confirmations were omitted with unknown subtype, the bound becomes 0–25. The one-case lower bound is therefore specific to Table 1 as reported.

## What the randomized comparison does not tell us yet

At the interim cut, distant disease had been **diagnosed** in 28/1,564 people assigned to intensified surveillance versus 16/1,563 assigned to standard care, a crude difference of **+0.77 percentage points** (descriptive two-sided Fisher p≈.094). That is a comparison of detected diagnoses at the current cut, not an estimate of more metastases being caused, a time-to-event analysis, or evidence of longer survival. The randomization compares the entire surveillance pathway, not ctDNA alone. In the [published protocol](https://doi.org/10.1371/journal.pone.0331203), CTC testing is scheduled at one year and is also triggered by a serum-marker rise; this further limits comparisons between observed test categories.

A marker-by-confirmation cross-tab with marker availability, imaging dates, and negative or unresolved workups would quantify how the diagnoses were reached. The randomized survival outcome is still needed to assess whether the combined pathway benefits patients. Neither the aggregate bounds nor the crude arm difference estimates what would have happened if ctDNA had been omitted from the panel.

## Replay

Run `python replay.py` (standard library only). The analytic bounds were checked with a separate linear optimization and the two-sided count comparison was reproduced with SciPy. This uses only published aggregate counts, no clinical records or privately supplied data. [Trial registration](https://clinicaltrials.gov/study/NCT05658172).

AI-assisted research note, not externally peer reviewed or clinical advice.
