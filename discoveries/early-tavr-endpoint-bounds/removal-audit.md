# EARLY TAVR: what remains when a valve procedure alone no longer counts?

**The reported 18.48-point gap in the share of participants with a primary event becomes 0.77 to 12.42 points after removing events counted only because an early valve procedure met the protocol's timing rule.** Every event allocation consistent with the reported margins still has fewer recorded events in the early-replacement arm. The smaller remaining gap is not necessarily statistically significant. It is not a new estimate of five-year risk.

This extends the [original aggregate audit](README.md) rather than estimating an effect in a new sample. It distinguishes *changing what counts as an event* from changing the patient's care. Urgent admissions, deaths, and strokes still count under the modified definition.

## Counts and bounds

All entries are people, as shares of the randomized arms where indicated. Differences are surveillance minus early replacement.

| Recorded comparison | Early replacement (455) | Surveillance (446) | Difference |
|---|---:|---:|---:|
| Original broad primary outcome | 122 | 202 | 18.48 pp |
| Emergency-department or same-day clinic admission, where counted as cardiovascular | 94 | 107 | 3.33 pp |
| Death, any stroke, or that acute cardiovascular admission | 121–122 | 123–174 | **0.77–12.42 pp** |
| Same outcome, *if* every adjudicated heart-failure hospitalization is among those acute admissions | 121–122 | 123–158 | **0.77–8.83 pp** |

The overlap is what matters. The protocol counted an early valve procedure or reintervention under its broad cardiovascular hospitalization definition, even if the procedure did not coincide with an emergency or same-day clinic admission. Some patients had both, or also had a death or stroke during available follow-up. Subtracting all early conversions would remove those people incorrectly.

## Sharp bounds from public counts

Let `H` denote the reported acute-admission category, `A` the early valve intervention category, and `X` death or any stroke. The FDA tables give `|H∪A|` = 95/186 and `|H|` = 94/107. Thus at most 1/79 people per arm can lose their primary-outcome status when `A` is dropped. This gives lower counts 121/123 for `X∪H`. The early count cannot exceed 122. For surveillance, the 41 deaths and 30 strokes include at least four overlaps proved by the death-or-disabling-stroke row (41 + 13 − 50), so `|X∪H| ≤ 107 + 41 + 30 − 4 = 174`.

With the extra, explicitly unverified nesting assumption that every adjudicated heart-failure admission `F` is in `H`, `|X\H| ≤ |X\F| = |X∪F|−|F|`. For surveillance this gives the tighter upper count 107 + 95 − 44 = 158. The main result does not require the assumption.

[An independent integer feasibility check](removals.py) attains both extremes, accounting for the published totals in both arms and the two baseline indication strata. The original gap falls by **6.06 to 17.71 percentage points** under recoding, equivalent to 33% to 96% of its original size. This is a sensitivity to the endpoint definition, not a causal estimate of what clinical deterioration was prevented. No date of first qualifying event can be recovered from these counts. Neither the direction of a fixed-time risk comparison nor an adjusted hazard ratio follows.

The randomized, separately defined exploratory composite of death, stroke, or adjudicated heart-failure admission (62 vs 95) retains a 7.67-point crude difference. Separately, the FDA reported two-year Kaplan–Meier estimates of **5.9% versus 5.7% for death or stroke**, which does not establish a two-year death-or-stroke benefit. These are distinct comparisons, not contradictory findings.

## Sources and replay

- [FDA Summary of Safety and Effectiveness Data, P140031/S182](https://www.accessdata.fda.gov/cdrh_docs/pdf14/P140031S182B.pdf), definition p. 10 and Tables 4–6 and 10. The [FDA-hosted product documentation](https://www.accessdata.fda.gov/cdrh_docs/pdf14/P140031S182D.pdf), Tables 137–139 and 143, repeats the relevant counts.
- [Randomized trial, Table 2](https://doi.org/10.1056/NEJMoa2405880) and [baseline-indications follow-up, Table 3](https://doi.org/10.1016/j.jcin.2026.08.016), same trial population. This audit uses the randomized denominators in the original publication and regulator.
- Run `python removals.py` with NumPy and SciPy (1.9+). The witnesses are mathematical contingency tables, not reconstructed individual records.

AI-assisted methods audit, not peer reviewed, not a new trial, and not treatment guidance. Only published aggregates and original replay code are included.
