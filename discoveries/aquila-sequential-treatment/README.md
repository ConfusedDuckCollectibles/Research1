# AQUILA: a longer time from randomization does not isolate response to later treatment

The [final AQUILA conference abstract](https://onlineprogram.hematology.org/paper-details.aspx?pid=693937) reports that early daratumumab improved trial-wide survival versus the monitoring strategy tested (seven-year survival estimates 87.8% versus 78.7%; hazard ratio 0.52). It also reports better PFS2 (hazard ratio 0.63, nominal P=0.0309). **Those are distinct from a comparison of how well first-line treatment for active myeloma worked once it started.** PFS2 starts at randomization, so it includes the waiting interval before active treatment, and early assignment can change who reaches that treatment. This note leaves the randomized survival comparison intact.

## What the publicly available count split constrains

The earlier May 2024 cutoff is the one with detailed public counts. The [FDA briefing, pp. 32 and 39](https://www.fda.gov/media/186527/download), gives 25 vs 38 recorded PFS2 events (194 vs 196 randomized) and six deaths without subsequent therapy in each arm, with nine vs 20 other deaths after subsequent therapy. The [sponsor briefing, Table 18 on p. 75](https://www.fda.gov/media/186528/download), gives 64 vs 105 starters of a first subsequent regimen in the safety populations (193 vs 196). The counts include the regimen mix actually used; not everyone received identical active-myeloma treatment.

Among nonstarters, a PFS2 event can only be a death. Up to six PFS2 events per arm could therefore have arisen before any subsequent therapy. Among starters, some deaths came after a progression already recorded as PFS2 and some may have been the first recorded PFS2 event. Subtracting those possibilities gives the ranges below. This is partial identification from margins, under a common definition of subsequent therapy across the source tables, not patient-level reconstruction.

| Quantity, at the May 2024 cutoff | Early daratumumab | Active monitoring | Early minus monitoring |
|---|---:|---:|---:|
| Recorded PFS2 events in all randomized people | 25/194 | 38/196 | −6.50 pp |
| Recorded PFS2 events among subsequent-therapy starters | 19–25 of 64 | 32–38 of 105 | −6.50 to +8.59 pp |
| Progression rather than death as the recorded PFS2 event among starters | 10–25 of 64 | 12–38 of 105 | −20.57 to +27.63 pp |

Allowing the one early-arm person outside the safety population to have started subsequent therapy changes the lower limits to −6.96 and −20.81 points, respectively; the upper limits are unchanged. If all six no-subsequent-therapy deaths in each arm counted as PFS2, the observed starter contrast would instead be −0.79 points on the 64/105 denominators. None of these is a risk measured at equal time since treatment, a confidence interval, or a causal treatment contrast. The margins for May 2024 are **not** substituted into the final PFS2 hazard ratio.

### Why even two separate final clocks are insufficient

In a synthetic fully observed example, let the first-line starts be months 30 and 60 under early treatment, and months 10 and 40 under monitoring. Let the randomization-clock PFS2 events be months 65 and 90 versus 45 and 70. Both early-strategy marginal curves look better. Within each arm, one chronological matching gives post-start intervals of 35 and 30 months; the opposite matching gives 60 and 5. Both matchings respect chronology. Keeping all the marginal curves unchanged, the early-strategy comparison at 30 months since treatment can be +50 or −50 percentage points. The example illustrates non-identification from marginal clocks and is not fit to the trial.

The FDA already flagged post-randomization selection in its earlier exploratory landmark analysis. The [trial registry](https://clinicaltrials.gov/study/NCT03301220), checked 2026-12-07, lists best response on first-line treatment as a separate outcome but has not posted it (anticipated January 2027). For a direct descriptive comparison, publish the regimen, first-line start date, joint progression/death and censoring times, and response in fixed windows since start. A causal sequence comparison would additionally need assumptions or a design addressing unequal regimens and selection into subsequent treatment.

## Fewer started active-disease treatment, not fewer exposed to any antimyeloma treatment

The final abstract reports 40.9% versus 59.2% receiving an active-MM regimen. At the documented safety denominators those percentages imply 79/193 and 116/196; 40.9% cannot come from an unweighted integer count out of 194. The numerator is an inference from the rounded figure, not a published final cross-tab. Using that interpretation, at least 193/194 early-arm participants received the early study drug or a subsequent active-MM regimen, versus 116/196 in monitoring, a difference of at least 40.30 percentage points, even though fewer later started treatment for active disease. This is a difference in whether treatment started, not a calculation of cumulative toxicity, clinic visits or treatment duration.

Run `python3 replay.py` and `python3 independent.py`; both use only the standard library. Exploratory aggregate-data audit, not peer reviewed or treatment guidance.
