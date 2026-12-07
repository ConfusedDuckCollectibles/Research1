# HIBISCUS: hemoglobin response without a reported serious or hepatic event

**Result.** In the randomized phase 3 HIBISCUS sample, the proportion who met the trial's week-24 hemoglobin response criterion and had neither a reported serious nor a reported hepatic adverse event was at least **14.77 percentage points higher** with etavopivat than placebo, even under the least favorable allocation of the published counts. The actual overlap was not reported. This is an exploratory aggregate-data result, not a trial endpoint, a treatment recommendation, or evidence that fatigue improved.

## Source and counts

The [ASH 2026 trial abstract](https://onlineprogram.hematology.org/paper-details.aspx?pid=695632) reports 93/191 versus 14/194 hemoglobin responders (>1 g/dL increase). The safety denominators are 191 and 193. At these denominators, the serious adverse-event percentages (13.6% and 20.2%) uniquely imply 26 and 39 people, not the 41 and 67 reported events. Hepatic adverse events were reported for 25 and 22 people. To use the randomized denominator of 194 on placebo, each unknown safety indicator for the one record outside the safety population is allowed either value; no matching of individual records is assumed.

| Week-24 hemoglobin response plus… | Etavopivat possible counts / 191 | Placebo possible counts / 194 | Sharp difference, percentage points |
|---|---:|---:|---:|
| No serious adverse event | 67–93 | 0–14 | +27.86 to +48.69 |
| No hepatic adverse event | 68–93 | 0–14 | +28.39 to +48.69 |
| Neither serious nor hepatic adverse event | 42–93 | 0–14 | +14.77 to +48.69 |
| No reported treatment-emergent event of any kind | 0–18 | 0–14 | −7.22 to +9.42 |

Let H be the number of responders and S and L the numbers with serious and hepatic events, out of N. At most S+L responders can be disqualified, so the lower count is max(0,H−S−L). The largest count is min(H,N−max(S,L)): nest the smaller harm group within the larger and place responders outside it as far as possible. Both endpoints are attainable. The script independently enumerates the possible overlaps within the response group. The observed direction would still hold if up to 28 more composite successes were reclassified adversely across the two arms from the worst-case table, but can reverse with 29 adverse changes; this is a count stress test, not a missing-data model.

## Sampling and interpretation

As a separate calculation, assuming independent participant sampling with a common Bernoulli risk within each arm, a conservative two-sided 95% interval is **+3.10 to +57.02 percentage points** for the both-exclusions contrast. Couple two 97.5% two-sided Clopper–Pearson arm intervals by Bonferroni; monotonicity in the success counts means that taking the envelope over feasible counts does not reduce coverage. This is a pointwise, unadjusted interval for an exploratory contrast, not part of the protocol's testing hierarchy. The sharp range in the table describes the trial sample and does not require this sampling model.

The response is defined at week 24 and the harms are those in the abstract's blinded-period safety summary (not a week-24 event-free analysis). Absence of a reported event is not proof it did not occur. The calculation does not establish mechanism, individual causality, longer-term safety, more crisis-free responders, or net benefit on outcomes that patients can feel. The contrast is not identified if the endpoint rules out all treatment-emergent events; the estimated change in fatigue did not meet the study's hierarchical testing criterion. For a stronger clinical interpretation, report the response-by-event cross-tabs, time windows, and handling of incomplete follow-up. [Registry NCT04624659](https://clinicaltrials.gov/study/NCT04624659) contained no posted results as of 2026-12-07.

Reproduce with `python3 replay.py` (Python standard library only).
