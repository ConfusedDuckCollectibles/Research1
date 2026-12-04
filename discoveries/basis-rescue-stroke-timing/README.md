# Were later rescue procedures driving the BASIS stroke difference?

**What the reported counts establish:** In the medical-management arm, ten patients had both a later revascularization and a qualifying clinical event. The report identifies ten patients whose stroke **prompted** that later procedure. These are necessarily the same ten. The other eleven later procedures contributed no patient to the published stroke-or-death endpoint. Even if we discard every control participant with any recorded qualifying revascularization, at least six of the 19 later strokes in the treated artery's territory remain, versus one reported in the initial-angioplasty arm.

This is an independent reading of the one-year counts, not a new clinical comparison or advice about angioplasty. The [December 2026 three-year report](https://doi.org/10.1001/jama.2026.23893) motivated revisiting the trial; its data are not used here.

## Reconstructing the overlap

[Sun et al., JAMA 2024, Table 2 and Results](https://pmc.ncbi.nlm.nih.gov/articles/PMC11378071/) reports 252 medical-management participants in the analyzed cohort. In that group the year-one report gives:

| Published count or rate | Medical-management arm |
|---|---:|
| Broad primary endpoint, including later revascularization | 34 people |
| Qualifying revascularization after day 30, through year one | 21 people |
| Of these, elective revascularization prompted by a qualifying ischemic stroke | 10 people |
| Ischemic stroke in the treated artery's territory after day 30, through year one | 19 people |
| Any qualifying revascularization by year one, including the first month | 24 people |
| Post hoc endpoint with revascularization alone removed | 9.1% |

The broad endpoint is the union of the stroke-or-death endpoint and later revascularization. Write the latter two patient sets as **H** and **R**. The broad count gives `34 = |H| + 21 − |H ∩ R|`. The ten stroke indications put at least ten people into the overlap, so `|H| ≥ 23`. But 9.1% rounded to one decimal in 252 people allows no more than 23 observed events. The upper bound also holds if we read the percentage as a standard Kaplan–Meier cumulative failure estimate with all participants entering at baseline: censoring can only raise that estimate relative to the crude count divided by the starting sample. Thus `|H| = 23` and the overlap is exactly ten. The ten recorded indications already fill it.

That leaves nine later-stroke patients outside the set of later revascularizations. Only three participants were in the all-year revascularization count but not in the later count, so at least six of those nine were not revascularized at any recorded time in the year. Relative to the starting study-arm sizes, deliberately throwing out as many control cases as possible by this rule leaves at least `6/252 − 1/249 = 1.98` percentage points in the observed count difference. This is a descriptive floor, not a risk estimate in a randomized subgroup. In particular, it does not prove whether anyone would have had a stroke if a procedure had been withheld.

## What this rules out, and what it doesn’t

The pattern cannot be explained entirely by strokes caused by the recorded rescue procedures. The ten strokes that triggered the **counted later** procedures cannot have been caused by those procedures, and at least six other control stroke patients had no reported qualifying revascularization at all. It does not rule out a complication of an earlier procedure, a repeat stroke after an initial stroke, or an event not captured in the published endpoint counts. It also does not remove the initial-treatment safety tradeoff: the main report counted 8 stroke-or-death events in the first 30 days with initial angioplasty versus 4 with medical management.

Run `python3 replay.py` to enumerate compatible overlaps and check the count bound. Based on published aggregate results only; independent and not peer reviewed.
