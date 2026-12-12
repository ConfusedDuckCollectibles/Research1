# HARMONIA: an early blood marker is not a randomized treatment comparison

[HARMONIA’s 2026 conference abstract, PS10-4](https://sabcs.org/events/2026/poster-spotlight-10-translational-insights-into-cdk4-6-inhibitor-resistance-and-novel-therapeutic-strategies/), reports larger early molecular changes with ribociclib (RIB) than palbociclib (PAL). It lists before–after tests separately by arm, but does not report a between-arm test or the paired biomarker tables. We checked how much the published numbers can establish about an actual treatment contrast.

| Public biomarker summary | RIB | PAL |
|---|---:|---:|
| Mean change in circulating tumor fraction, cycle 1 to cycle 2 | −62.1%, within-arm p=.04 | −39.6%, within-arm p=.14 |
| Share below the 3% tumor-fraction cutoff | 50% to 75%, within-arm p=.04 | 50% to 59%, within-arm p=.62 |

**In a same-completer interpretation, none of the 270 paired tables consistent with those rounded percentages gives a conventionally significant comparison of the change between arms.** The smallest two-sided permutation p-value is **0.22887**. The calculation allows every paired denominator up to the randomized number in each arm (25 and 24), every overlap of the low-fraction classifications, and every pairing of those arm-specific tables. It does not use the quoted within-arm p-values to choose a favorable or unfavorable table.

## Exact bounds on the threshold comparison

Let an individual’s change in low-fraction classification be −1, 0 or +1. For each feasible table, use the absolute difference in arm mean changes and enumerate all reallocations of the observed changes to the same-sized analyzed groups. The favorable table is itself not a claim about the real patient records: it has 5 positive changes among 20 RIB completers and 2 among 22 PAL completers, with no negative changes in either arm. The exact tail is 117590305770 / 513791607420. Across all feasible tables the benchmark p-values range from 0.22887 to 0.82897. A second implementation enumerates integer hypergeometric weights and obtains the same endpoints.

The reported RIB 50% to 75%, p=.04 does **not** match a two-sided exact McNemar calculation for any table under the same-completer assumption and usual rounding. It *can* be reproduced by other conventions: for example, 6 gains and no losses among 24 paired patients give continuity-corrected p=.04123; 7 gains and 1 loss give mid-p=.03906. PAL also has compatible examples. This is not evidence that the investigators miscalculated: their pairing, analysis population and test are unspecified. For the illustrative pair in which both within-arm p-values are reproduced using the continuity-corrected test, the treatment-contrast permutation p-value is .3130.

The permutation check is a descriptive benchmark conditional on exchangeability among analyzed patients. **It is not a reconstruction of the randomized analysis** if blood draws were missing differentially, denominators differed between visits, timing differed, or a stratified/adjusted estimand was used. The actual tables and prespecified comparison are needed. A continuous measurement can carry information lost by thresholding.

## Separate sensitivity for the continuous marker

Under a same-estimand, independent-arm Wald approximation the reported means and within-arm p-values give an RIB-minus-PAL difference of −22.5 percentage points, with approximate p=.578. If instead each reported within-arm p came from a paired t-test on exactly that reported mean scale, a conservative bound over every possible paired size from 2 to 25/24 and rounding uncertainty gives a between-arm Welch p-value **at least .1327**. This uses the smallest plausible standard errors and largest possible Welch degrees of freedom for each pair of sample sizes, not a fit to individual participants. It does **not** apply to a different scale, rank test, or covariate-adjusted analysis.

## What this does not change

Clinical progression-free survival remains the main endpoint: HR .62 (95% CI .32–1.22; p=.17). The 49-person randomized HER2-enriched group was far below its planned size, and the [trial registry](https://clinicaltrials.gov/study/NCT05207709) records termination for slow enrollment. We do not infer equal treatment effects, a treatment recommendation, or a validated surrogate for patient outcomes. The arm-specific declines and effect-size estimates can be useful hypotheses; neither a within-arm p-value nor a threshold transition establishes between-arm benefit.

### Reproduce

```sh
python replay.py         # Python 3 with SciPy
node independent.mjs     # separately written exact integer enumeration, no dependencies
```

Scope: public aggregate research only. No patient-level data were used or reconstructed. Not externally peer reviewed.
