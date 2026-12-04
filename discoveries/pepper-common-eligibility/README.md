# Reconstructing PEPPER's group eligible for all three treatments

The PEPPER trial compared aspirin, warfarin and rivaroxaban after hip or knee replacement. Not everyone could have been assigned to all three: medical exclusions, which drugs sites could provide, and the later end of warfarin enrollment changed eligibility. The published pairwise tables therefore describe overlapping but different populations. Their event counts let us recover one shared subgroup exactly, without patient records.

## What the same subgroup shows

These are **recorded-event fractions in the modified per-protocol analysis**, not the paper's weighted six-month risks. “All three” refers to options available at randomization, not treatments received. The two primary outcomes were death or symptomatic venous clot, and a safety composite including bleeding, wound reoperation or myocardial infarction.

| Assigned drug | Eligible for all three | Death or symptomatic clot | Primary safety event |
|---|---:|---:|---:|
| Aspirin | 3,960 | 45 (1.136%) | 116 (2.929%) |
| Warfarin | 3,297 | 31 (0.940%) | 109 (3.306%) |
| Rivaroxaban | 3,174 | 30 (0.945%) | 111 (3.497%) |

The common group contains 10,431 participants. It retains the same descriptive tradeoff: the aspirin arm recorded a higher fraction of death-or-clot events but a lower fraction of safety events than either comparator. This does not tell us whether more people had **either** outcome on aspirin. In the aspirin-versus-rivaroxaban comparison, every published count is compatible with anywhere from 1.513 percentage points fewer to 0.568 points more people with either outcome on aspirin. The corresponding range versus warfarin is 1.317 points fewer to 0.760 points more. Both signs are possible because the tables do not report which people had both outcomes. These are exact bounds on recorded fractions, not confidence intervals or treatment effect estimates. This illustrative composite does not assign clinical weights to its components.

## How to reproduce it

The [primary report](https://doi.org/10.1056/NEJMoa2602435), Methods, requires eligibility for at least two trial regimens and restricts each pairwise comparison to participants eligible for both. For a fixed treatment arm, its two pairwise sets therefore cover the entire arm in the modified per-protocol analysis. The intersection is the group eligible for all three. Apply inclusion–exclusion to participants and to each recorded outcome separately. For example, aspirin's two pairwise effectiveness numerators are 54 and 68, and the aspirin arm total is 77. Thus 54 + 68 − 77 = 45 recorded effectiveness events among participants eligible for all three. The denominators and safety counts are reconstructed the same way.

For effectiveness count E, safety count S and subgroup size N, the count with either outcome lies between max(E,S) and min(N,E+S), inclusive. The replay enumerates every compatible overlap to verify both ends; it also exhaustively tests all four-cell assignments for sizes 1–7. Run `python3 replay.py` (standard library only).

This reconstruction uses the article's Results and Tables 2–3. It does not undo post-randomization exclusions, account for censoring or baseline imbalances, reproduce the original multiplicity adjustment, or establish noninferiority. A weighted analysis of the shared population and a combined person-level outcome would require the appropriate outcome records. No clinical recommendation follows.
