# VESALIUS-CV: deaths without a known cause and the limits of the mechanism claim

**Finding.** Moving deaths between cardiovascular and noncardiovascular causes cannot change the all-cause comparison. It can reverse either cause-specific **crude** comparison, but if only officially undetermined deaths are relabeled, a reversal requires a very asymmetric assignment: at least an **81.6-percentage-point difference** between the two arms in the fraction of undetermined deaths assigned to the tested category. The threshold is substantially lower if the analysis also treats the less-certain sudden-death cases as ambiguous. Neither exercise estimates a new hazard ratio or overturns the observed all-cause mortality difference.

## Sources and counts

[Giugliano et al.](https://doi.org/10.1161/CIRCULATIONAHA.126.082436) and the [investigators' presentation](https://timi.org/wp-content/uploads/2026/09/Robert-Giugliano-Effects-of-Evolocumab-on-Fatal-Outcomes-in-Patients-Without-a-Prior-MI-or-Stroke-Pre-specified-Analysis-of-the-VESALIUS-CV-Trial.pdf) list cardiovascular deaths 156 vs 195, other known deaths 229 vs 268, and undetermined deaths 49 vs 76. The [trial registry](https://clinicaltrials.gov/study/NCT03872401?tab=results) confirms randomized denominators 6,129 (evolocumab) and 6,128 (placebo) and counts 434 vs 539 for all-cause deaths. The count gap is 105, of which 27, or about 26%, is in the undetermined category. This is an accounting identity, not a share of a causal benefit.

The all-cause crude difference is −1.7146 percentage points. The article's 5-year Kaplan–Meier rates are 7.9% vs 9.7% and reported HR 0.80 (0.70–0.91). Crude proportions over available follow-up and 5-year time-to-event estimates are different summaries. The investigator slides note that the mortality p-values are nominal: nonsignificant coronary heart disease death stopped the prespecified testing hierarchy before the all-cause result.

## Reassigning causes

For any pair of reassigned counts x,y, add x to the treatment category count and y to the placebo category count and use the original denominators. For the other category assign the complement. Sharp ranges are obtained by opposite endpoint assignments; the resulting two crude differences always sum to the same all-cause difference. The discrete reversal thresholds below are the smallest difference between treatment and placebo assignment fractions, found over all integer assignments.

| Uncertainty scenario | CV death crude difference, pp | Minimum assignment imbalance to reverse CV | Non-CV death crude difference, pp | Minimum assignment imbalance to reverse non-CV |
|---|---:|---:|---:|---:|
| Undetermined deaths only (49, 76) | −1.877 to +0.163 | 81.63 pp | −1.877 to +0.162 | 81.63 pp |
| Plus sudden-death cases left out of the investigators' witnessed/arrest-only analysis (97, 116 total) | −2.660 to +0.815 | 49.48 pp | −2.530 to +0.946 | 41.24 pp |

In the first row, equal proportions of undetermined deaths assigned to either category always preserve the observed direction. In the second row, the presentation's witnessed/arrest-only subset is 39 vs 47 out of 87 vs 87 total sudden cardiac deaths. The exercise adds the 48 and 40 outside that subset to the ambiguous pools and subtracts them from known CV. It does **not** assert that any clinical adjudication was wrong. The point estimates cannot both reverse under a single assignment because their sum is fixed and negative. None of these bounds accounts for sampling variability, and cause-specific hazard ratios require the underlying times.

## Why the public margins do not reproduce the 78% pathway estimate

The authors' multistate analysis attributes an estimated 78% of the non-CV mortality signal to changes in preceding nonfatal CV events, conditional on the model. The registry gives the separate margins for participants with its MI/stroke/revascularization endpoint (674 vs 834) and the article gives 229 vs 268 non-CV deaths. Neither supplies the treatment-specific overlap and temporal order needed to reconstruct the pathway. The registry event endpoint is also not a direct substitute for the model's dated nonfatal state.

As a concrete nonidentification check, one can construct two aggregate cross-tabs with exactly these margins. Even if we impose an illustrative 2-to-6 crude association between ever having a registry CV event and non-CV death in each arm, their overlaps can be 65 vs 65, or 46 vs 85. In the first example none of the 39-death raw gap occurs among the people with both recorded outcomes; in the second all 39 does. The within-arm crude risk ratios are approximately 3.21/2.03 and 2.03/2.95 respectively. These figures are not time-ordered and the association restriction is not a reimplementation of the authors' 2-to-6 time-dependent comparison. More generally, assigned treatment is randomized, but developing a post-randomization event is not. The example identifies what the released margins cannot determine, not whether the authors' model is appropriate or whether its estimate is accurate.

## Reproduce

Run `python3 verify.py` using only the standard library. It checks all integer reassignments against the algebraic bounds and the fixed all-cause identity, and verifies the two synthetic overlap tables. See `results.txt`. This is an aggregate sensitivity analysis, not medical advice or an externally peer-reviewed result.
