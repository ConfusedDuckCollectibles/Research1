# What the SCD-CARRE abstract establishes about acute events and transfusion harms

In the [public SCD-CARRE abstract](https://onlineprogram.hematology.org/paper-details.aspx?pid=695084), 46.5% of participants assigned monthly red-cell exchange had no acute clinical event or death, compared with 25.3% assigned standard care. Those percentages correspond to **40 of 86 versus 22 of 87**. The observed difference is **21.22 percentage points** (unadjusted 95% Newcombe interval 6.93–34.37; Fisher p=.0043). Thus, the reported benefit is visible in the fraction of people with no event, not only in the number of repeat encounters among people with events. This diagnostic is not the trial's primary recurrent-event model.

The abstract also reports more of several transfusion-associated outcomes in the exchange arm but does not say which occurred in the same people or in people already counted as having an acute event. We calculated what can be said about **being acute-event-free and having none of a specified group of harms** without assuming any of those overlaps.

| Which harms disqualify a person from this descriptive outcome? | Possible successes, exchange | Possible successes, standard care | Observed exchange minus standard care |
|---|---:|---:|---:|
| None: event-free only | 40 | 22 | +21.22 pp |
| Delayed hemolytic reaction or catheter thrombosis | 33–40 | 21–22 | **+13.08 to +22.37 pp** |
| Also new red-cell alloimmunization | 23–40 | 18–22 | **+1.46 to +25.82 pp** |
| Also reported ferritin increase | 8–40 | 10–22 | **−15.99 to +35.02 pp** |

These are sharp bounds on the **observed proportions**, not confidence intervals. Even the first safety-inclusive row has a conservative range of compatible unadjusted 95% intervals extending below zero (outer endpoints −0.79 to +35.41 pp). The data do not establish a statistically robust advantage for every joint outcome. Ferritin increase is an adverse marker as reported, not a diagnosis of organ iron overload. A patient may value it differently from acute encounters, catheter thrombosis, or a delayed hemolytic reaction. These composite rows do not presume equivalence of severity or cover every treatment burden.

## How the overlaps were bounded

The abstract's reported safety counts, exchange versus standard care, are 3 versus 0 for delayed hemolytic reactions, 4 versus 1 for catheter thrombosis, 10 versus 3 for new red-cell alloimmunization, and 15 versus 8 for increased ferritin. We treat these as people with each outcome and use the randomized analysis denominators of 86 and 87. Rather than summing adverse counts as if they were distinct people, we enumerate all union sizes from the largest individual count through the sum (capped by the arm size). For each feasible union, we enumerate the possible overlap with the event-free set. This permits an adverse event already counted as an acute encounter to contribute nothing further to the composite. An independent integer program assigns the complete joint contingency tables and agrees on all bounds.

For the event-free counts alone, reclassifying six otherwise event-free exchange participants as having an event or death, with no change on standard care, makes Fisher p≥.05 (19 are needed to reverse the observed direction). This is a hypothetical one-sided sensitivity, not a claim that six or more records were incomplete. The public abstract does not supply sufficient censoring detail for a new fixed-time survival analysis.

## What aggregate data do not tell us about severity

Coarsening the trial's [six-level DOOR outcome](https://doi.org/10.1016/j.ahj.2026.107542) to three categories (event-free, alive after an acute event, death), the counts are 40/43/3 versus 22/61/4. In random cross-arm pairs, the exchange participant has the better category **60.54%** of the time when ties count as half. Restoring the unreported rank distribution among survivors with events leaves that probability between 43.01% and 78.07% from these margins alone. To cancel the coarsened advantage, exchange patients would have to win fewer than about 20% of comparisons within that middle group, counting ties as half. The full trial did report a favorable adjusted ordinal odds ratio (0.49), which this coarse exercise does not re-estimate or dispute.

The [trial registry](https://clinicaltrials.gov/study/NCT04084080) defines the primary endpoint as a composite of death and unplanned SCD-related healthcare encounters. The abstract reports seven deaths total and does not give a complete breakdown of the encounter types or person-level safety overlaps. These data therefore do not establish a mortality effect, a hospital-only effect, an individualized tradeoff, or a net effect including elective procedures.

## Replay

Run `python3 bounds.py` and `python3 independent.py` with Python 3, NumPy and SciPy. All inputs are published aggregate counts. This analysis has not been externally peer reviewed.
