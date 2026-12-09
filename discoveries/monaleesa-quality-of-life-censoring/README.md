# Ribociclib and quality of life: what the published counts say about censoring

**Finding.** In the pooled MONALEESA quality-of-life analysis, at least **206 of 819** ribociclib participants and **272 of 709** placebo participants were censored on the global-health outcome before the 24-month landmark. Even knowing the exact number of observed events before month 24 would not identify which arm had lower 24-month event risk without assumptions about outcomes after censoring. The risk-set counts and total event counts are enough to show this for **every** possible allocation of the observed events to before versus after month 24.

The source is [Fasching et al., JAMA Network Open, 8 December 2026](https://doi.org/10.1001/jamanetworkopen.2026.44862), Figure 1A. The paper's time-to-event comparison estimates a benefit under its censoring approach (HR 0.81, 95% CI 0.68–0.96; median 47.9 vs 40.2 months). The endpoint combines sustained worsening of the global-health score with death. This audit neither refits the hazard ratio nor tests a pure questionnaire outcome, progression-free survival, overall survival, or safety.

## Count-only check

At a landmark immediately before time t, let N be the initial risk set, R the printed number still at risk, E the total observed events over follow-up, and e the unreported number of observed events before t. At most R of the E events can still occur in observed follow-up, so:

    max(0, E − R) ≤ e ≤ min(E, N − R).

The number censored before the landmark is N − R − e. If the recorded events and event-free statuses are held fixed but outcomes after censoring are unknown, the completed-data risk can range from e/N to (N − R)/N. This is a missing-outcome sensitivity calculation, not a claim that censored participants in fact experienced these events.

At 24 months, the ribociclib arm has N=819, R=326, E=287, and the placebo arm has N=709, R=188, E=249. Subtracting the maximum possible observed counts from N − R yields the two censoring floors above. Counts alone imply at least 61 observed events before 24 months in the placebo arm, since at most 188 of its 249 observed events can occur later. The highest possible *observed* event proportions in the two arms are 35.0% and 35.1%, respectively. Each is below the other arm's *completed-data upper limit* (60.2% for ribociclib, 73.5% for placebo). Therefore, holding any admissible pair of observed counts fixed, imputing all unresolved outcomes as events in one arm and none in the other allows either direction for the absolute risk difference. This also works for each tabulated landmark from 8 through 48 months with these counts.

For scale, if no censored participants in the control arm had an unobserved event by month 24, a hidden event rate above **58.35%** among censored ribociclib participants suffices to make the ribociclib risk higher even for the least favorable admissible observed-count allocation. Conversely, with no hidden events in the ribociclib arm, a rate above **40.76%** among censored placebo participants suffices to make the placebo risk higher. Rates here are proportions of censored people; discrete assignments can round upward to the next person. These are worst-case sufficient rates, not estimated tipping points for the patient records, and not evidence that either pattern is plausible.

## Interpretation

The paper's visit-specific questionnaire completion rates and the Kaplan–Meier risk sets use different denominators. A high completion percentage for an expected visit does not rule out extensive censoring from the composite analysis. The published methods censor at specified ends of observation or treatment and can also censor a deterioration after two or more missing assessments. An audit of the causal size of the quality-of-life component would require, at minimum, landmark counts of score events, deaths, and reasons for censoring, including what was observed after stopping treatment. The calculations here apply only to the aggregate composite endpoint and assign no outcomes to named people.

`inputs.csv` contains the public at-risk counts from Figure 1A through month 48. Run `python3 replay.py > replayed.csv && diff -u results.csv replayed.csv`. The script checks the closed-form sufficient rates by exact enumeration across the integer event-count ranges.
