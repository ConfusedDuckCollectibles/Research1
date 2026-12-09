# How much evidence did the youth trial find for earlier versus later eating?

**Finding.** The main BMI outcome did not distinguish the two schedules, and the only nominal signal among the three anthropometric comparisons identified as primary in the table footnote does not survive a three-test Holm correction. In an independent sensitivity calculation, the nominal relative-weight point estimate would reach zero if the mean outcome among unmeasured participants shifted by **4.31 percentage points in opposite directions** from the fitted-model anchor in the two arms. Smaller opposite shifts of at most two points would not erase the point estimate, but this does not recalculate its confidence interval.

[Source: Bakhsh et al. (2026), Figure 1 and Tables 1–2](https://doi.org/10.1001/jamanetworkopen.2026.46827); [registry NCT05740254](https://clinicaltrials.gov/api/v2/studies/NCT05740254). This is a check of the public aggregate evidence, not a treatment recommendation.

## The outcome and which tests count

The article's abstract, methods and sample-size calculation identify percentage of the age- and sex-specific 95th-percentile BMI reference at week 24 as the primary outcome. The registry lists one analogous 24-week reference-based outcome, although its wording says weight rather than defining the exact BMI calculation. Table 2's footnote calls this measure, relative weight change, and absolute weight change primary outcomes. Under the single-primary reading, the between-arm result was not significant: **1.84 points** (late minus early, 95% CI **−0.23 to +3.92**, p=.08). It also does not demonstrate equivalence: the interval includes an advantage larger than the 2.2-point between-arm difference the trial was designed to detect.

Under a sensitivity interpretation treating all three anthropometric outcomes in the footnote as one family, the nominal p=.03 for relative weight becomes **.09** by Holm, which does not require the outcomes to be independent. Allowing for two-decimal rounding of .03 still leaves its adjusted p at least .075. This is a transparent alternative analysis, not an assertion that Holm was the prespecified plan. The relative weight result remains suggestive rather than a second independent confirmation of the BMI difference. There was no standard-care-only group, so changes from baseline in both arms cannot demonstrate that either schedule itself improved outcomes.

## Missing outcomes

For relative weight, week-24 measurements were available for 37 of 48 early-arm and 37 of 46 late-arm participants. The paper used longitudinal models under a missing-at-random assumption. Instead of refitting those models without the data, use their published 1.83-point late-minus-early contrast as an anchor. If the unmeasured participants' mean changes deviate from the model's expected means by dE and dL, the simple completed-arm-mean sensitivity is

    1.83 + (9/46) dL − (11/48) dE.

Taking dE=+d and dL=−d erases the point estimate at d=4.308. If only one arm shifts, the required changes are +7.985 points in the early arm or −9.353 in the late arm. If only the reported scheduling withdrawals shift in opposite directions (five early and one late), the required shift is 14.535 points. These are hypothetical thresholds, not estimates of what those participants experienced, and they do not give new p-values or account for covariance in the fitted longitudinal model.

A parallel calculation for the BMI endpoint uses the 46/44 participants with baseline data and 71 with a week-24 value. If those 71 come from the two sets of 37 completers, the opposite shifts needed to erase the BMI contrast range from 4.351 to 4.381 BMI-reference points across all allowable arm splits. This amounts to a sensitivity in the baseline-eligible subset only; the paper notes that adult age can make this BMI reference inapplicable.

The later schedule passed the study's within-arm adherence benchmark, while the earlier schedule did not significantly exceed it. These two separate threshold tests are not a statistical test of adherence differences between the arms.

## Replay

Run `python3 replay.py` and compare with `results.txt`. The routine uses only the published counts and three nominal p-values; no individual records or new claims of safety, weight loss, or applicability to other children are made.
