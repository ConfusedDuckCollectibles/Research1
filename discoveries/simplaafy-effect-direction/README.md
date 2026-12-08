# SIMPLAAFY: an imaging risk ratio points in the opposite direction from its table

In the published supplement to the [SIMPLAAFY randomized trial](https://doi.org/10.1001/jama.2026.21361), the exploratory aspirin-versus-reduced-dose-anticoagulant table has a reversed comparison in its device-thrombus row. The listed arm counts and the neighboring absolute-effects table agree on the direction: **more 45-day device-related thrombus was detected with aspirin**, not less. This correction does not change the primary randomized comparison with dual antiplatelet treatment (DAPT), and an imaging finding is not a stroke outcome.

## Reporting check

In Supplement 3, eTable 4 (PDF page 13) lists 16 cases (2.7%) for aspirin and 5 (0.9%) for a reduced-dose non–vitamin K oral anticoagulant (NOAC). The printed relative risk is 0.31 (95% CI 0.11–0.84). The other rows use aspirin as numerator; the thrombus row is consistent with **NOAC divided by aspirin**. To express this row in the table's aspirin-versus-NOAC direction, invert the displayed estimate and swap and invert the confidence endpoints: approximately **3.23 (1.19–9.09)**. Inverting rounded values gives approximate numbers; it is not a refit of the trial model. Allowing every imaging denominator compatible with the two counts and one-decimal percentages gives an unadjusted aspirin/NOAC risk ratio from **2.80 to 3.23**, always above 1. eTable 3, panel B, independently reports an aspirin-minus-NOAC risk increase of about 1.8 percentage points. We checked the table in the journal PDF as well as the publication’s other tables.

## Distinguishing the primary result from stroke protection

The six-month net composite combines death, any stroke, systemic embolism and major bleeding. Among participants included in the main binary analysis, the published marginal counts constrain the number who experienced **death or any stroke**, with systemic embolism absent, even though the joint event table was not released:

| Assigned group | Possible number with death or any stroke | Evaluable clinical denominator |
|---|---:|---:|
| DAPT | 14–19 | 596 |
| Reduced-dose NOAC strategy | 15–17 | 603 |
| Aspirin | 10–12 | 598 |

If U is the primary union count, B the major-bleeding count, and D,S the death and stroke counts, the sharp range is max(D,S,U−B) to min(U,D+S). The code also checks this by enumeration. On these observed denominators, the non-bleeding risk difference versus DAPT is −0.70 to +0.47 percentage points for reduced-dose NOAC and −1.52 to −0.34 for aspirin. These are bounds over possible overlaps, not sampling confidence intervals, a mediation analysis, or evidence of a separate confirmed stroke effect. Each arm recorded only four ischemic strokes at six months in the supplement; the study was not designed to show ischemic-stroke equivalence at that time.

We separately assigned a primary event to every non-evaluable participant in a monotherapy arm and no event to any non-evaluable DAPT participant, the adverse endpoint assignment for the risk-difference contrast. Using the full randomized denominators, the pairwise Farrington–Manning score check still clears the **prespecified +7.2 percentage-point** margin: the 97.5% upper bounds are **+4.10** for the reduced-dose strategy and **+1.85** for aspirin. A Wilson/Newcombe check gives +4.09 and +1.86. These are standalone worst-case binary sensitivity calculations, not reconstructions of the study's time-to-event analyses or a proposed noninferiority margin for stroke alone.

## Replay and sources

Run `python3 check.py` (standard library only). The check transcribes only aggregate numerical inputs from [Reddy et al., JAMA](https://doi.org/10.1001/jama.2026.21361), Supplement 3 eTables 2–4 and the prespecified margin from Supplement 2. Supplement 3 copy checked: SHA-256 `c77d55ee446c7119dbb041bf8000fa5a4af212e771f761c7a23941b0ce0b1455`. The [study registry](https://clinicaltrials.gov/study/NCT06521463) is NCT06521463. This is an independent reporting and sensitivity check, not peer reviewed or treatment advice.
