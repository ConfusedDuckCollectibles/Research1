# ADORE: the 72-week composite events are not a death count

**Finding.** The ADORE figure's risk and censoring table implies 17 events in 67 edaravone participants and 4 in 33 placebo participants at the 72-week display point. That curve is for **death or qualifying respiratory support**, not death alone. The published death-only Kaplan–Meier estimate rules out 17 edaravone deaths by 72 weeks in that same cohort: it allows at most **14**, without making an assumption about why participants were censored. An additional, explicitly conditional interval reconstruction is consistent with **13 and 4** deaths. This does not establish a mortality effect. ADORE's primary functional comparison was inconclusive.

## Two survival outcomes

The [72-week figure](https://ars.els-cdn.com/content/image/1-s2.0-S1474442226003364-gr3.jpg), panel A, shows edaravone 29 at risk (21 censored) and placebo 14 (15 censored) from starting counts 67 and 33; the residuals are 17 and 4. The terminal curve heights match the [registry](https://clinicaltrials.gov/study/NCT05178810?tab=results) time-to-death, tracheostomy or prolonged noninvasive-ventilation outcome (0.728 vs 0.870). Compare [the journal supplement](https://ars.els-cdn.com/content/image/1-s2.0-S1474442226003364-mmc1.pdf), Table S5, whose separately labeled overall survival estimates are 0.791 (0.667–0.873) vs 0.870 (0.688–0.949). On these reported estimates, choosing the composite changes the survival difference from −7.9 to −14.2 percentage points. Subtracting these gaps is a descriptive comparison of two estimators, not a causal effect on ventilation or a risk difference for a competing event.

If d death events occur out of N entrants, the Kaplan–Meier estimate is at most (N−d)/N. With nobody censored before deaths, it equals that fraction; earlier censoring can only lower the estimate for a fixed death count. Allowing for rounding, the active-arm estimate is at least 0.7905. With 17 deaths the upper bound would be only 50/67, or 0.7463; even 15 would be too many. Consequently at least three of the 17 composite events cannot correspond to deaths by week 72 in that cohort. The separate trial-wide adverse-event tally spans a different population and is not a replacement denominator.

### Conditional check using both confidence limits

If Table S5 uses a nominal two-sided log-minus-log Greenwood interval, the rounded confidence limits additionally constrain the number of deaths. If deaths occur at risk counts n_i (expand ties consecutively),
```
−log(S) = sum log(n_i/(n_i−1)),
G = sum 1/[n_i(n_i−1)].
```
For each i, log(n_i/(n_i−1))² ≤ 1/[n_i(n_i−1)] by Cauchy–Schwarz on the integral of 1/x over [n_i−1,n_i]. A second application gives log(S)² ≤ dG. Transforming the two reported limits gives their total width w=2z√G/|log(S)|; therefore d≥(2z/w)². Using the widest widths permitted by rounding gives minima of 13 and 4, while the survival estimates cap the counts at 14 and 4.

For the 14-death case, two or more censors before the last death give a maximum possible survival of (54/67)(51/52), even if all censors are placed as late as possible. That is below 0.7905. The only 0- or 1-censor patterns consistent with the printed estimate give lower confidence limits ≥0.6724, not 0.667. Explicit synthetic count sequences for 13 and 4 deaths reproduce all three rounded values. Hence the conditional reconstruction gives 13 and 4, not 17 and 4. We did not confirm the interval transformation directly in the supplement; the assumption-free upper bound of 14 is the primary conclusion. These are possible aggregate risk sequences, not recovered individual outcomes.

## Two registry-versus-publication distinctions

- At week 48 the registry's observed mean changes (171 vs 76 people with recorded scores) are −11.2 vs −10.8, yielding **−0.40** points. The [trial article](https://pubmed.ncbi.nlm.nih.gov/43051186/) reports a model-based **+0.78** (95% CI −1.44 to +3.00). Neither is evidence of a reliably positive or negative functional effect; the sign flips between summaries with different analysis rules. The registry means cannot reproduce the published adjusted contrast without the longitudinal model and data.
- For the placebo week-24 slope, the [public registry API](https://clinicaltrials.gov/api/v2/studies/NCT05178810) gives SE **0.265** while the journal supplement Table S3 gives **0.0265** for the same −0.2445-point/week estimate. The printed journal arm limits −0.2967 and −0.1923 are consistent with the latter, not the former. This tenfold discrepancy is in a secondary result's reported precision; it is not evidence of an error in the primary estimate.

## Reproduce

Run `python3 replay.py` (Python standard library). It verifies the event-count bound, the log-minus-log rounding and independent 14-death exclusion argument, and the numerical summaries. It uses public aggregate values only; no individual data or treatment recommendations. Not externally peer reviewed.
