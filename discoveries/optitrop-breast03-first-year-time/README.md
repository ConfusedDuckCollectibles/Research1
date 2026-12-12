# OptiTROP-Breast03: what the first year of follow-up shows

In the first year after randomization, the published curves estimate **about 2.74 additional months alive without documented progression** for sacituzumab tirumotecan versus chemotherapy. Estimated time alive overall differed by just **0.31 months** at this interim cut. Most of the difference in the first-year curves was therefore a shift from time alive after progression to time alive before progression. These are descriptive averages across randomized groups. **They do not establish a survival benefit.**

This is a new calculation from the public curves of [Fan and colleagues' randomized trial](https://doi.org/10.1056/NEJMoa2611997), not a new clinical trial, a comparison with another antibody–drug conjugate, or treatment guidance. The analysis was AI-assisted and has not been externally peer reviewed.

## Three states during the first 12 months

| Average time since randomization | Sacituzumab tirumotecan | Chemotherapy | Difference |
|---|---:|---:|---:|
| Alive, before first documented progression | 9.73 mo | 6.99 mo | +2.74 mo |
| Alive, after first documented progression | 1.85 mo | 4.28 mo | −2.43 mo |
| After death, within the 12-month window | 0.42 mo | 0.73 mo | −0.31 mo |

The first two rows sum to mean time alive during the window: 11.58 versus 11.27 months. All three rows sum to 12. The table doesn't describe a typical individual or estimate survival *conditional on progressing*. The last row is simply the remainder of the fixed time window.

## Comparing like estimands

We integrate Figure 1B (overall survival) and **Figure S2** (blinded central-review progression-free survival under the treatment-policy strategy) from randomization to month 12. Both are intention-to-treat estimates that continue to count the relevant events after a switch to subsequent treatment. We do **not** use the main Figure 1A progression curve to partition survival: it censors before subsequent treatment for its hypothetical analysis. An identical reported hazard ratio in the two analyses does not establish identical curves.

At time t, the estimated proportions in the three states are PFS(t), OS(t)−PFS(t) and 1−OS(t). Integrating these proportions over the same fixed interval gives mean time in each state. No cross-tabulation or reconstruction of participants is necessary to obtain those marginal point estimates. Both survival estimates still depend on their own assessment and censoring rules. The trial reported 97 deaths at this interim cut, and the overall-survival comparison did not meet its prespecified interim significance boundary.

## Reproduce

Run `bash replay.sh` with Poppler, curl, Python, NumPy 2+, SciPy and Pillow. It fetches the [published main PDF](https://mediacenteratypon.nejmgroup-production.org/NEJMoa2611997.pdf) and [authors' supplement](https://mediacenteratypon.nejmgroup-production.org/NEJMoa2611997_appendix.pdf), checks both hashes and extracts the relevant figures. No publisher images or underlying individual records are redistributed.

The reader reconstructs Figure 1B from its vector steps and validates published landmarks at months 12 and 18. Figure S2 uses its original embedded 5,753-pixel plot, axis ticks detected from the original image, and three different vertical color quantiles to reduce sensitivity to censor marks. Independent left and right rectangle sums after monotonic projection check the integration. Across these plot-reading settings the 12-month progression-free time contrast is 2.67–2.82 months. This range measures **digitization sensitivity**, not statistical uncertainty. No confidence interval for the time-state contrasts is claimed from the figures. Progression-free time is also not necessarily symptom-free, free of treatment side effects or quality-adjusted time.
