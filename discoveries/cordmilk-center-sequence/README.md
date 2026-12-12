# CORDMILK: the small overall difference masks a split by center and sequence

The [CORDMILK randomized trial](https://doi.org/10.1001/jama.2026.24529) did not find a clear effect of umbilical cord milking on moderate or severe hypoxic-ischemic encephalopathy or death during the birth hospitalization. In the released counts, the small overall difference masks larger contrasts in opposite directions. **The two referral centers account for the direction of the overall difference, but both started with the same treatment.** The available aggregates cannot separate a referral-center effect from changes over time at those sites.

## What the released counts show

A pooled contrast compares cord milking with early clamping. Outcomes and denominators come from eTable 3 in the article's Supplement 3. These are descriptive absolute differences, **not** subgroup estimates from the trial's adjusted model.

| Group | Cord milking | Early clamping | Difference |
| --- | ---: | ---: | ---: |
| All seven centers | 271/1,667 | 280/1,781 | +0.54 percentage points |
| Three centers that began with cord milking | 130/760 | 103/809 | +4.37 points |
| Four centers that began with early clamping | 141/907 | 177/972 | −2.66 points |
| Both designated referral centers | 103/478 | 71/525 | +8.02 points |
| Other five centers | 168/1,189 | 209/1,256 | −2.51 points |

Giving the two treatments the same center mix changes the overall contrast only slightly, to +0.55 points. The corresponding standardized estimates are +8.02 points at referral centers and −2.52 elsewhere. Leaving either referral center out flips the overall standardized difference to −0.91 or −0.54 points. Leaving out any other center does not flip it.

The two periods are not interchangeable: grouping by the published site sequence gives 17.73% with the endpoint in each center's first period, versus 14.22% in its second, across both treatments. This is not a calendar trend estimate or a test showing that time caused the site contrast. It illustrates why a pooled result from a subgroup whose sites all began with the same treatment can reflect when patients were enrolled, which patients a site saw, or how the outcome was assessed, as well as a treatment effect. There are only seven randomized centers. The trial's primary mixed-effects model adjusted for calendar quarter and clustering; its adjusted odds ratio was 1.10 (95% CI 0.77–1.56). These descriptive calculations neither reproduce nor overturn that analysis.

## Two reporting checks

- The first cord-milking quarter in eTable 4 prints **6/51 (10.5%)**. The fraction is 11.8%, and the quarter table has six fewer cord-milking infants than the main analysis. **6/57** is the unique one-cell change to that denominator that agrees with the displayed percentage and restores the total. This is an inferred reconciliation, not a verified correction. Equal-quarter-mix standardization using it gives an overall +0.79-point difference; that is separate from adjusting jointly for center and quarter.
- Summing each center's first assigned period in eTable 3 yields 760 and 972 infants. The main baseline table instead lists 768 and 980 delivered in phase 1. The published totals cannot establish the source of that mismatch. The earlier period remains higher by at least 3.21 points **if** the only discrepancy is that 16 infants shown in period two belonged in period one, with outcome and arm totals unchanged. This bound does not apply to other explanations for the discrepancy.

A site-by-quarter table and a prespecified analysis would be needed to test whether the contrast in the referral centers persists after accounting for timing and baseline severity. These data do not establish that either strategy helps or harms that subgroup, and do not address longer-term development.

## Replay and sources

Run `python -B replay.py`. The script uses only aggregate integer counts from eTables 3–4 and the article's Table 1; [example output](results.txt) is included. To verify the source PDF's revision, pass a downloaded copy of Supplement 3 as the argument. The [article](https://jamanetwork.com/journals/jama/fullarticle/2857930) and [published protocol](https://doi.org/10.1186/s13063-025-09197-8) describe the design and analysis. No individual records or publisher materials are redistributed. This audit has not been independently peer reviewed.
