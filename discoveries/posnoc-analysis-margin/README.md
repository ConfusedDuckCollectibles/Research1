# POSNOC: one extra recurrence removes the sensitivity analysis’s noninferiority finding

The randomized POSNOC trial asked whether further underarm treatment could be omitted after breast surgery in patients with one or two sentinel lymph nodes containing macrometastases. Its prespecified primary analysis did **not** demonstrate noninferiority, but the analysis by original assignment among participants with the outcome available did. Replaying the trial’s confidence interval shows why the results land on opposite sides of the margin: **both the changed denominators and two additional control-arm events were needed.** One additional recurrence in the omission arm is enough to remove the sensitivity result.

## Reconstructing the crossing

The [trial protocol, §12](https://njl-admin.nihr.ac.uk/document/download/2046420#page=42) specifies the two-sided 95% Miettinen–Nurminen interval and an upper limit no greater than +2 percentage points. The [investigators’ SABCS abstract (GS2-5)](https://sabcs.org/events/2026/general-session-2-2/) reports the primary numbers, and the [presenter’s primary-outcome slide](https://pbs.twimg.com/media/HZMQo4EWgAAG5Q-.jpg?name=orig) reports both sets of counts and explicitly identifies the denominators as participants with the five-year outcome available. Positive values denote more recurrences after omission.

| Comparison | Omission | Further treatment | Risk difference (95% interval), percentage points |
|---|---:|---:|---:|
| Prespecified per protocol | 14/831 | 5/820 | +1.075 (+0.051 to +2.268) |
| By original assignment, outcome available | 14/876 | 7/860 | +0.784 (−0.268 to +1.944) |
| Use larger denominators only, keep primary event counts (hypothetical) | 14/876 | 5/860 | +1.017 (+0.042 to +2.150) |
| Use changed event counts only, keep primary denominators (hypothetical) | 14/831 | 7/820 | +0.831 (−0.274 to +2.052) |
| Add one otherwise unrepresented omission-arm participant with recurrence (hypothetical) | 15/877 | 7/860 | +0.896 (−0.170 to +2.081) |

One fewer control-arm recurrence at the same denominator also moves the sensitivity upper limit above the margin (to +2.047). If all additional known treatment adherers are added to the primary denominators and **none** has recurrence, the illustrative upper limit is still +2.086 (14/902 vs 5/882). These are count-level sensitivities, not assertions about what the omitted participants experienced or why the analysis sets differed.

## Treatment received is a different question

Conference compliance counts imply a measured separation in receipt of axillary treatment of about 89.18 percentage points, not 100. Under a deliberately simplified fixed-dilution model, dividing the sensitivity interval’s +1.944 upper limit by 0.8918 gives +2.179 points. A contrast of at least 97.18 percentage points would be needed for that arithmetic to remain within the +2 margin. This is **not** the trial’s complier estimate: the adherence and five-year outcome denominators differ, and an actual complier analysis requires linked treatment, outcome and censoring information and identifying assumptions. The protocol planned a complier analysis; the publicly presented primary table used here does not report it.

## Reproduce and scope

Run `python3 replay.py` (standard library). It fits the nuisance probability both by solving the constrained score equation and by separately maximizing the binomial likelihood, then inverts the score test. Both agree with the reported unadjusted limits to the published precision. The original slide’s adjusted per-protocol upper limit was +2.10, and its bootstrapped time-to-event sensitivity upper limit was +2.04; those were not fit from these aggregate counts.

This separates the arithmetic of the two reported analyses. It does not identify the effect on survival, provide individualized treatment guidance, or replace the prespecified primary result. Not externally peer reviewed.
