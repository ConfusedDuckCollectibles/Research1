# PIFPAF-PFA: how sensitive is the longer-episode finding?

**The signal survives an exploratory check across the five reported episode-duration cutoffs, but two differently classified records in the added-ablation group would tip that check.** This does not overturn the prespecified result or establish a clinical benefit.

[Roten et al., JAMA, Table 2](https://doi.org/10.1001/jama.2026.17598) randomized 206 patients with symptomatic persistent atrial fibrillation to pulmonary vein isolation with or without added posterior wall isolation. The prespecified primary comparison for first recurrence at least 30 seconds long did not demonstrate a reduction (reported rate ratio 0.75, 95% CI 0.51–1.09). The strongest of five secondary duration cutoffs was an episode lasting at least one day (10 vs 25 observed, reported rate ratio 0.37, 95% CI 0.18–0.78). The authors already interpret the secondary outcomes as exploratory. The secondary duration cutoffs were specified in the statistical analysis plan, but not in the protocol.

## Reconstructed check

Because the cutoffs are nested, the *counts* at the cutoffs reconstruct a seven-category distribution of each participant's longest recorded episode. In order from at least seven days down through no qualifying recorded episode, the nominal randomized-arm counts are `8,1,1,17,8,16,51` and `15,6,4,14,10,14,41`. The last categories include any incompletely monitored event-free records. The grouped pseudo-outcome is not the paper's censoring-aware Kaplan–Meier or rate-ratio analysis.

We treated the 102/104 assignment as a hypothetical **unstratified** random allocation, conditional on the pooled categories, and tested the maximum absolute standardized event-count difference across the five duration cutoffs. An exact combinatorial dynamic program weights each allocation by how many exchanges of labels produce it. The observed maximum is at one day. The resulting tail area is **0.02460** for the five secondary duration cutoffs and **0.02773** if the short primary cutoff is included. A seeded simulation independent of the dynamic program reproduced those numbers within Monte Carlo error. They do not adjust for all 29 secondary outcomes or recover the trial's center- and scar-stratified randomization.

We then moved one or two added-ablation records from any below-one-day category to any at-least-one-day category, leaving controls unchanged. These are hypothetical changes, not inferred missing outcomes. Recomputing the maximum-cutoff test gave:

- One moved record: 0.03619–0.04621 across 12 distinct grouped tables.
- Two moved records: 0.06002–0.07942 across 60 distinct grouped tables.

This checks sensitivity to observation or classification, not whether any such error occurred. The arithmetic retains a substantial raw imbalance at one day even after two moves. A benefit on clinical outcomes, including repeat procedures or hospital visits, is a separate question.

## Replay

Run `python3 durations.py` and `python3 grid.py`. These use the standard library and aggregate source counts only. Optional: `python3 validate.py` uses NumPy for the independent seeded shuffle check. The exact replications are not adjusted for the paper's censoring, are not a reanalysis of patient records, and should not guide individual treatment. Prepared with AI assistance; no external peer review.
