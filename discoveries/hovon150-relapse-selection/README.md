# HOVON150: remission selection alone does not erase the recorded relapse contrast

[HOVON150's public ASH abstract](https://onlineprogram.hematology.org/paper-details.aspx?pid=695078) reports 487 randomized patients in its IDH1-mutant cohort. At its interim analysis, 88% assigned ivosidenib and 76% assigned placebo achieved remission after induction. Among those in remission, 7% versus 33% had a reported relapse. The trial's randomized primary endpoint, which also counts induction failure and death, was event-free survival (HR 0.32, 95% CI 0.22–0.48). The question here is narrower: **could the early remission difference alone make the later relapse comparison look better?**

At the published margins, **no**: even if the arms brought different patients into remission and that selection were maximally unfavorable, the documented relapse proportion in the subgroup that would have achieved remission under either assignment is at least **9.21 percentage points lower** on ivosidenib. This is a bound based on the published sample proportions, not a confidence interval, time-to-relapse estimate, or treatment recommendation. For the outcome of **relapse or death after remission**, the published margins alone do **not** identify the direction in that subgroup.

## Results

All differences below are ivosidenib minus placebo. We allow every integer count consistent with the published whole-percent rounding.

| Documented endpoint among always-remitters | No assumption about who responds | If no patient would remit only on placebo |
|---|---:|---:|
| Relapse | −39.58 to −9.21 percentage points | −33.15 to −23.95 |
| Death after remission | −16.87 to +14.22 | −14.13 to −1.67 |
| Relapse or death after remission | −56.45 to +5.01 | −47.28 to −12.04 |

The last column imposes an unverified individual monotonicity assumption and is not the primary result. For the combined endpoint we allow every overlap between documented relapses and post-remission deaths consistent with the two published margins.

Among all randomized patients, **not achieving remission or having a documented relapse after remission** was 30.12–31.76 percentage points less frequent in the active arm. If instead we count induction nonremission, relapse, or death after remission, the difference remains 21.10–39.59 points in favor of active treatment under all allowable overlap patterns, without using follow-up times. This is a crude recorded-events contrast, not the trial's time-to-event estimate.

Two checks distinguish the limits of the result:

- The always-remitter relapse bound tips if **15** additional active-arm remitters are counted as relapses, with no additional placebo relapses and the most adverse compatible allocation. Fourteen cannot tip the bound. We do not know that any such unrecorded events occurred.
- Counting every reported active-arm post-remission death as an additional relapse cannot eliminate the **all-assigned documented-relapse gap**, even with zero overlap of active deaths and relapses and no corresponding reclassification on placebo. At least 9.12 percentage points remain under that sensitivity test. This does not rescue the always-remitter **relapse-or-death** comparison from nonidentification.

## Why the bounds work

In each arm let r be the marginal fraction achieving CR or CRi and e the marginal fraction achieving it and then having the recorded event. Let q be the fraction who would remit under either assignment. Its feasible range is max(0,r_active+r_placebo−1) through min(r_active,r_placebo). In one arm the always-remitter event mass can range from max(0,e−r+q) to min(e,q): there are only r−q remitters outside the overlap in which to place events. The extreme differences combine the adverse ends for the two arms and divide by q. Breakpoints occur where a min or max switches; between them the difference is a constant plus a constant divided by q, so the script only needs interval endpoints.

The abstract provides 244 and 243 randomized, and integer-rounded arm percentages for remission and the two outcomes among remitters. Compatible remission counts are 214–215 and 184–185; compatible relapse counts are 14–16 and 60–61, respectively. The exact Python breakpoint search and separate JavaScript mass-grid enumeration agree. The sample-margin result does not account for random variation: a conservative illustrative simultaneous 95% marginal confidence rectangle for one rounding-compatible count table contains configurations with either sign. This is not a new efficacy trial or a substitute for a survival analysis.

The [registered endpoint](https://clinicaltrials.gov/study/NCT03839771) censors remitters at last assessment if no relapse or death is known. The abstract does not give exact joint event histories, follow-up by randomized arm, or a mature overall-survival estimate. Differential censoring, competing risks, consolidation and transplant strategies, and follow-up timing cannot be separated causally from these summaries. The analysis addresses this trial's IDH1 cohort only; it says nothing about the IDH2 arm, other regimens, or long-term survival.

## Replay

- `python3 replay.py`: exact fractional bounds and rounding-compatible counts.
- `node independent.mjs`: independent overlap search and tipping-point check.
- `python3 sampling.py`: optional conservative sampling sensitivity using SciPy.

The source is the publicly posted conference abstract and registry, not unpublished meeting slides or patient records. This analysis has not been externally peer reviewed.
