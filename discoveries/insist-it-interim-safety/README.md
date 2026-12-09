# What the early-stopped INSIST-IT stroke trial can resolve

The [INSIST-IT randomized trial](https://doi.org/10.1038/s41467-026-79177-2) did not establish a benefit of adding intra-arterial tenecteplase after reperfusion for basilar artery occlusion. This audit separates three questions: whether the complete cases favor one group, whether the secondary outcome looks unusual after inspecting the whole disability scale, and whether the public record can recover an independent post-interim comparison.

**Bottom line:** The observed disability distributions favor control at all six cutoffs. The highlighted excellent-recovery comparison is less persuasive under an exact fixed-sample benchmark. The interim counts cannot be uniquely reconstructed, and missing safety assessments make the direction of the bleeding difference uncertain.

## Disability and outcome selection

Figure 2's rounded percentages give unique counts, cross-checked against Table 2. At 90 days, scores 0 through 6 (no symptoms through death) are 8, 7, 6, 9, 8, 6, 31 with tenecteplase, and 9, 15, 3, 7, 8, 8, 18 with control. The single unobserved 90-day outcome in the full analysis set is in the control arm. Assigning it either way leaves the observed excellent-recovery difference between −16.23 and −14.78 percentage points, and the observed mortality difference between +13.80 and +15.25 points. These bounds address missingness, not sampling uncertainty.

The paper reported a nominal adjusted P value of 0.038 for the secondary excellent-recovery cutoff (scores 0–1). Under an **unadjusted fixed-sample label-allocation benchmark**, the exact two-sided tail probability for that cutoff is **0.0594**. Scanning six disability cutoffs and taking the largest standardized difference gives **0.1532** (one-sided in the observed adverse direction: **0.0705**). The calculation conditions on the pooled seven-category histogram and counts allocations with a multivariate hypergeometric distribution. These are sensitivity benchmarks, not replacement trial P values: they do not reproduce minimization of treatment assignments, covariate adjustment, the unplanned interim look or multiplicity across all outcomes.

## Can the later participants independently confirm the early signal?

The report gives 58 intervention and 49 control participants at the unplanned interim review. The [public peer-review correspondence](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-79177-2/MediaObjects/41467_2026_79177_MOESM3_ESM.pdf) describes approximately 20% versus 35% excellent recovery, and 30.7% versus 20.6% **10-day** mortality. The excellent-recovery rate of 20% is not the conventional whole-percent rounding of an integer count out of 58. Neither reported interim mortality percentage can come from 58 and 49 using conventional rounding to one decimal; both do match the final analysis denominators. Endpoint-specific interim denominators or underlying counts are not given in these materials, so subtracting reconstructed interim numbers as though they were known is not justified.

Assume the 107 are a subset of the 143 observed outcomes and use only the reported *directions* of the interim differences. Exact enumeration admits either direction among the other 17 intervention and 19 control participants, for both excellent recovery and 10-day mortality. If instead the interim percentages are assumed accurate within 1.1 percentage points and to use those full denominators, the implied later comparisons favor control. That is a sensitivity scenario, not recovery of the actual interim data or independent replication. The authors also explain that their original and final adjusted odds ratios used different methods, so the change cannot isolate the contribution of later observations.

## How much is missing in the bleeding comparison?

Symptomatic intracranial hemorrhage within 24 hours was reported for **4/65** intervention and **3/63** control participants, although the full analysis set included 75 and 69. Exhaustively assigning the ten and six unobserved endpoint values yields an intervention-minus-control risk difference between **−7.71 and +14.32 percentage points**. This is a worst-case range, not a confidence interval or a claim that either extreme is clinically likely. No new recommendation on stroke treatment follows from this audit.

## Replay

Run `python check.py` with standard Python. To cross-check the table and interim rates, convert the [main PDF](https://www.nature.com/articles/s41467-026-79177-2.pdf) and the correspondence PDF above with `pdftotext -layout`, then run `python check.py insist.txt insist-sup3.txt`. The companion Monte Carlo program independently verifies the all-cutoffs benchmark using 500,000 draws.
