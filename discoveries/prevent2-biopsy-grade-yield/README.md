# PREVENT-2: different grade yield, not more cancers detected overall

The [December 2026 PREVENT-2 report](https://doi.org/10.1001/jamaoncol.2026.5015) compared two repeat prostate-biopsy approaches. Among the qualifying biopsies, the transperineal arm found more grade group 2 or higher (GG2+) cancer, but fewer grade group 1 findings. Those two shifts go in opposite directions when the question is whether the biopsy detected cancer of **any** grade.

| Detection among qualifying biopsies | Transperineal (486) | Transrectal (475) | Crude difference |
| --- | ---: | ---: | ---: |
| Any reported cancer grade | 343 (70.58%) | 347 (73.05%) | −2.48 percentage points |
| GG2 or higher | 211 (43.42%) | 171 (36.00%) | +7.42 percentage points |
| GG1 | 132 (27.16%) | 176 (37.05%) | −9.89 percentage points |

The crude interval for any grade runs from −8.14 to +3.21 percentage points. The exact three-category test detects a difference in the pattern (p=0.0037), but the rank test for an overall shift toward higher grades does not (p=0.275). These are unadjusted diagnostics, not substitutes for trial estimates, site-aware inference, or adjustments for multiple outcomes. The grade groups are treated as mutually exclusive patient categories, as described in the [trial registry](https://clinicaltrials.gov/study/NCT04815876?tab=results). When an analytic score gives GG1 detection one unit, GG2+ must get more than 1.334 units for the crude average to favor transperineal testing; that is a mathematical threshold, not a clinical valuation. A different mix of reported grades does not establish improved diagnostic accuracy against a gold standard, fewer advanced cancers later, or a survival benefit.

The registry lists 526 assigned to transperineal and 514 to transrectal. If we instead ask what the detection difference could have been had every randomized participant had an interpretable assigned biopsy, treating the 40 and 39 absent journal results as unknown, the GG2+ difference could range from −0.74 to +14.45 points. Tipping the GG2+ point difference below zero with no additional transperineal GG2+ would require 36 of the 39 absent transrectal results to be GG2+. This extreme assignment is a limit on what the totals alone prove, not an estimate of what happened. It does not treat people who had no procedure as having an observed negative biopsy.

## The registry is not interchangeable with the journal

The [posted results JSON](https://clinicaltrials.gov/api/v2/studies/NCT04815876), first posted August 24, 2026, gives 486 versus 477 completed outcomes. The transperineal GG2+ count is 209 there, versus 211 in the journal despite the same denominator. The transrectal GG1 count is 175 versus 176 in the journal despite the journal's smaller denominator. The aggregate inputs do not reveal whether cohort changes, definitions or corrections explain these discrepancies. Repeating the crude analysis with the registry's own numerators and denominators gives +7.15 points for GG2+ and −2.37 points for any grade, so it does not change the two directions.

The registry also lists seven-day pain as **64 ± 16** and **33 ± 8.3**, for transperineal and transrectal respectively, explicitly as means and standard deviations on a 0–10 scale. Neither mean can be correct for that scale, and neither standard deviation can be correct under the posted denominators. A sample restricted to [0,10] has sample SD at most 5 times the square root of n/(n–1). This incompatibility is separate from the journal's plausible *procedural* pain means of 3.8 and 3.2. We did not infer a decimal correction, alternative unit or seven-day direction.

The infection estimate of zero versus two after repeat biopsy remains inconclusive; the paper reports that six of eight infections in the pooled analysis came from the separate first-biopsy trial. The grade and registry checks do not establish a different infection result or recommend a biopsy route to an individual.

Run `python3 replay.py` with SciPy. Exact three-category weights use integer hypergeometric probabilities. Only published aggregate counts and specification labels are used; no individual records. Independent and not peer reviewed.
