# SYNSTAR01: progression, toxicity, and the global-health scale

In the [interim SYNSTAR01 randomized trial](https://pubmed.ncbi.nlm.nih.gov/43139048/), median progression-free survival was 10.1 months on SYS6010 vs 5.7 months on platinum–pemetrexed (independent-review HR 0.36). The published numbers support slower progression. They do not establish that more of the same people responded **without** severe toxicity or that they maintained better overall health. We also found a discrepancy in the printed global-health scoring instructions that affects what would count as deterioration if the formula were applied literally.

## Global-health scoring discrepancy

The statistical analysis plan in the [published appendix](https://ars.els-cdn.com/content/image/1-s2.0-S0140673626023378-mmc1.pdf), pp. 33–34 of the analysis plan, correctly identifies the global-health score as the average of questionnaire items 29 and 30, each scored 1–7. Its next paragraph uses divisor 3 for the non-function scores, which on its face includes overall health. The [EORTC scoring manual](https://qol.eortc.org/app/uploads/sites/2/2018/02/SCmanual.pdf), version 3.0 scoring table and equations, instead uses the item range of **6** for this two-item scale. The plan's printed division by 3 would map the answers to 0–200, not the stated 0–100.

This matters for the appendix's 10-point global-health deterioration endpoint. For example, answers shifting from (5,5) to (5,4) decrease by **8.33 points** under the manual, below threshold, but **16.67** under the literal printed equation, above threshold. Across all possible complete baseline/follow-up answer pairs, the only decreases that switch classification are those of 8.33 standard-scale points. The script enumerates them as a check; their frequency in that artificial enumeration says nothing about how often they occurred in the trial.

The public data do not establish which formula the investigators actually applied; the discrepancy could be a documentation error. Figure S5 reports a median time to global-health deterioration or death of **3.1 vs 5.1 months**, HR 1.26 (95% CI 0.97–1.62), not a demonstrated improvement in overall health. There is a nominally favorable dyspnea result, but the analysis plan's confirmatory testing sequence is PFS then overall survival, not the symptom outcomes. Neither the PFS result nor the global-health HR proves a difference in overall survival.

## Progression and harm: what the margins can identify

Appendix Table S1 records 73/199 versus 135/200 progression-or-death events at the interim cutoff. Table S2's analysis counting new treatment as an event still favors SYS6010 (HR 0.42, 95% CI 0.32–0.55). As a distinct robustness check, reclassifying any subset of all special-censoring cases (18 vs 19, excluding people without an event at last imaging) leaves the crude event-count gap between **21.77 and 40.32 percentage points** in favor of SYS6010. These are counts at the data cutoff, not fixed-time risks; this does not remove ordinary censoring or reproduce the hazard ratio.

The [trial sponsor's dated results](https://www.hkexnews.hk/listedco/listconews/sehk/2026/1204/2026120401536.pdf) give 57.3% vs 38.5% independent-review objective response, equivalent to 114/199 and 77/200. Appendix Table S6 gives severe treatment-related adverse events in 129/197 and 66/192 treated participants. Without the overlap, the exact possible counts of responders without such an event are **0–70 of 199** vs **3–77 of 200**, letting the safety status of the ten randomized-but-untreated participants vary. The between-arm difference therefore ranges from **−38.50 to +33.68 percentage points**. Using all grade ≥3 treatment-emergent events or only treatment-related serious events also leaves both directions possible.

These bounds describe what aggregate records permit. They do not estimate a causal effect on the joint outcome, which would need participant overlap and a shared time horizon. They are not treatment recommendations.

## Replay

Run `python replay.py` using the Python standard library. The inputs are published aggregate counts. The response/safety check enumerates every feasible 2×2 table and checks against its closed-form bounds. The plan and the manual are linked above; no patient records or clinical images are included.
