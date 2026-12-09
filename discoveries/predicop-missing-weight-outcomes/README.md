# PREDICOP: what missing measurements could change

**Finding.** In the PREDICOP breast-cancer survivorship analysis, the published counts support better one-year weight control under a common success rate among unmeasured participants in both groups. The direction is not identified under completely unrestricted missing outcomes. If the unmeasured intervention participants had the same success rate as the measured intervention group, **102 of 115** unmeasured controls would have to meet the endpoint to erase the crude advantage. Those are sensitivity scenarios, not estimates of outcomes after dropout.

[Bonet et al. (2026)](https://doi.org/10.1001/jamanetworkopen.2026.47517) report an adjusted 19.7-percentage-point advantage for their post hoc composite: staying within the healthy BMI range or losing at least 5% of weight, depending on baseline BMI. The calculation here starts from the reported counts instead of treating adjusted probabilities as observed event counts. The analysis set had **164 successes among 270 measured out of 321** intervention participants, versus **95 among 208 measured out of 323** controls. Thus 51 and 115 outcomes are unresolved for this composite. That is a different denominator from the paper's raw missing *weight* counts of 47 and 113.

| Outcome and population | Observed-only advantage | If missing success rates are identical between arms | With unrestricted missing outcomes |
|---|---:|---:|---:|
| Weight-control composite, 644-person analysis set | +15.07 pp | +1.96 to +21.68 pp | −13.93 to +37.57 pp |
| Same composite, all 699 originally randomized | +15.07 pp | +3.89 to +17.53 pp | −21.11 to +42.53 pp |
| **Any** weight loss, BMI ≥25 at baseline | +28.05 pp | +12.40 to +30.80 pp | −5.92 to +49.12 pp |

The second row holds the same measured results fixed and treats everyone else as unresolved. It is a deliberately broader count-only envelope, not a reanalysis of the original randomization with complete follow-up.

For the last row, Figure 2B and Table 2 report any weight loss for **117 of 165** measured intervention participants and **48 of 112** measured controls, from 202 and 177 with BMI ≥25 at baseline. The sign is still not guaranteed without assumptions, but overturning it is harder: even if **all 65** unmeasured controls lost weight, at most **11 of 37** unmeasured intervention participants could have lost weight. If the unmeasured intervention group instead matched its measured 70.9% rate, even universal success among the unmeasured controls could not erase the difference. This is not the same outcome as at least 5% weight loss.

## What this tests

For each arm with S measured successes, M unresolved outcomes, and a denominator N, fill in an assumed success rate q among unresolved participants and compute (S+Mq)/N. The unrestricted bounds put all unresolved successes in one arm and none in the other, and are sharp for the stated binary completion problem given only the aggregate counts. The common-rate interval varies q from zero to one; the point where one arm reverses the contrast is also checked by exact enumeration of integer counts. These ranges are not confidence intervals or estimates adjusted for site and baseline BMI. They complement, rather than reproduce, the paper's modeling assumptions and sensitivity analyses.

The [registered trial's primary endpoint](https://clinicaltrials.gov/api/v2/studies/NCT02035631) concerns five-year recurrence. This paper reports an exploratory one-year body-composition analysis, not evidence that the intervention prevents recurrence or improves survival. The registry API had no posted results when checked. No individual records or treatment recommendations are involved.

## Replay

Run `python3 replay.py > replayed.txt && diff -u results.txt replayed.txt`. The script uses exact integer/rational arithmetic and the aggregate counts in the paper.
