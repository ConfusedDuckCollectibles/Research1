# PIPERS: the early stroke-or-TIA signal survives counting every death

The [PIPERS randomized trial](https://jamanetwork.com/journals/jamaneurology/article-abstract/2857633) reported 24 recurrent ischemic strokes or transient ischemic attacks (TIAs) among 744 patients assigned to PCSK9 inhibitors plus background therapy, versus 74 among 716 controls. The [journal’s public summary](https://jamanetwork.com/journals/jamaneurology/fullarticle/2857631) confirms the arm denominators and aggregate deaths and functional outcomes. We asked what can be learned without knowing whether the same individuals experienced those outcomes.

| 30-day outcome | Treated event count | Control event count | Treated minus control, percentage points |
|---|---:|---:|---:|
| Reported ischemic stroke or TIA | 24 | 74 | −7.11 |
| Stroke, TIA, **or death**, allowing every possible overlap | 24–31 | 74–79 | **−7.81 to −6.17** |
| **Excellent function and no stroke/TIA**, allowing every possible overlap | 411–435 | 285–359 | **+5.10 to +18.66** |
| Recurrent ischemic stroke alone, with no available breakdown | 0–24 | 0–74 | −10.34 to +3.23 |

So the observed recurrence difference cannot be explained away by the 7 versus 5 deaths. A joint outcome requiring both a recurrence-free month and excellent function also favors the intervention **as a sample point estimate for every overlap**. That does not establish inferential significance for the joint endpoint: the least favorable compatible count table (411 vs 359) gives an illustrative unadjusted Newcombe interval of −0.02 to +10.19 points. This is not the trial's prespecified analysis or an interval that accounts for all uncertainty about the overlap.

The public margins alone cannot establish a stroke-only benefit. To even erase the stroke-only point difference in the scenario with all 24 treated recurrences being ischemic strokes, at least 51 of 74 control recurrences would need to be TIA-only. We did not verify the actual breakdown in the restricted full text; this is a threshold, not a claim about what happened.

## Registry timing and interpretation

The [WHO trial record](https://trialsearch.who.int/Trial2.aspx?TrialID=ChiCTR2400084027) lists first enrollment as January 22, 2024, registration as May 9, 2024 (108 days later), and explicitly marks registration as non-prospective. It lists both the stroke/TIA and mortality endpoints and the mRS 0–1 functional endpoint. This verifies that they were in the public registry by that record, **not** that the public registration preceded enrollment. We did not establish when a separate protocol was locked, or any outcome switching. The journal describes open-label treatment with blinded adjudication; neither these bounds nor retrospective registration demonstrate bias or remove the possibility of differential event detection. There is no inference here about longer-term disability, mortality, or treatment for any particular person.

## Replay

Run `python3 bounds.py`; no third-party packages are required. The exact bounds consider all possible sets with the stated published counts; each extremum is attainable given those counts alone. A second calculation enumerates all feasible 2×2 overlap tables from the cell constraints and confirms the ranges. The ranges are not confidence intervals. The derived composite endpoints are exploratory; no individual records were used.
