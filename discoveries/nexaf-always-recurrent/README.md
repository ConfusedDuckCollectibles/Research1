# NEXAF: less total time in atrial fibrillation does not identify who benefited

The [NEXAF randomized trial](https://doi.org/10.1136/bmj-2026-091648) found less time in atrial fibrillation (AF) with assignment to coached exercise plus usual care. This independent replay asks a narrower causal question: **did the assignment reduce AF time among people who would still have had an episode under either assignment?** Those people cannot be picked out from either arm. The public data allow us to quantify exactly how strong an assumption is needed to answer.

- The raw mean burden was **3.87% vs 7.10%**, and recreating the authors' two-part model gives a **3.36 percentage-point** contrast, consistent with the reported 3.4. Recurrence itself was similar: **111/146 vs 115/148** in the release (exercise vs usual care). The original trial randomized 295; the 294 released burden observations are our analysis population.
- Without assuming who would recur under each assignment, the two arms' measured burdens allow **−4.29 to +12.09 percentage points** of exercise-associated reduction among always-recurrent patients, after standardizing by the six recruitment-center-by-AF-type strata. Thus the sign is not identified in this subgroup.
- With these empirical strata, the lower bound remains favorable only if at most **about 5.14% of the whole analysis population** would recur under exercise assignment but not usual care. This is a threshold, **not** an estimate of that fraction. The analogous pooled threshold is **4.03%**. Sampling uncertainty means these point thresholds are not confidence limits.
- Capping recorded burden at 20% before averaging leaves a **1.44-point** crude gap, about 44% of the uncapped gap. Thus **56% of the mean gap comes from the portion of recorded burdens above 20%**. That does not mean benefit was exclusive to such participants: clipping changes the outcome, not which participants are included.

## Identifiability test

Let (Y_1,Y_0) be the percentage of monitored time in AF under exercise assignment and usual care; (R_j=1[Y_j>0]). All causal meanings refer to randomized *assignment*, not exercise received or exercise isolated from other care. The published monitor endpoint counts episodes lasting at least six minutes. The target is (E[Y_0-Y_1mid R_0=R_1=1]). Comparing the two groups with observed recurrent AF conditions on a post-assignment outcome and does not identify that target.

Within each observed design stratum (k), let (w_k) be its pooled weight and (p_{jk}) its recurrence rate in arm (j). The always-recurrent mass (m_k), measured as a fraction of the whole analysis population, is in
[
w_kmax(0,p_{0k}+p_{1k}-1) le m_kle w_kmin(p_{0k},p_{1k}).
]
If the share recurring only under exercise assignment is limited to (d), then (sum_k m_k ge sum_k w_k p_{1k}-d). Given (m_k), the lowest usual-care minus exercise mean contrast uses the bottom (m_k) of the recurrent usual-care outcome mass and top (m_k) of the recurrent exercise mass in that stratum. Reverse the choices for the upper bound. The residual recurrence mass pairs with the other arm's zero outcomes, and the remaining zero mass pairs with itself. Consequently every feasible trimmed construction extends to a full joint allocation, and the extrema are sharp for the fixed empirical marginals and restriction on (d). This adapts [Lee-style selection bounds](https://doi.org/10.1111/j.1467-937X.2009.00536.x) to the observed recurrence outcome, with a cap on departures from one-way monotonicity.

| Maximum share recurring only under exercise assignment | Pooled gap, pp | Design-stratified gap, pp |
|---:|---:|---:|
| 0% | +2.57 to +4.25 | Infeasible on the exact empirical stratum marginals |
| 2% | +1.17 to +5.97 | +2.29 to +5.95 |
| 4% | +0.02 to +6.89 | +0.70 to +6.91 |
| 5% | −0.54 to +7.29 | +0.09 to +7.30 |
| No restriction | −6.13 to +12.55 | −4.29 to +12.09 |

For the exact empirical stratum marginals, some strata have higher recurrence in the exercise arm, so the smallest feasible cap is 1.93%; **this is not evidence that random population recurrence probabilities violate monotonicity**. Even under pooled (d=0), the simple compatible-resample bootstrap is unstable: the lower endpoint's 2.5th percentile is below zero, and only 3,792/6,000 resamples had compatible empirical margins. These are diagnostics, not formal confidence sets. The point bounds account for unobserved cross-assignment association, not sampling or monitor error.

## Distribution and inference checks

The two-part adjustment uses the posted notebook's center and AF-type terms, equal-level predictions, and Gaussian integration for the transformed positive burden. Using its alternative empirical residual approach gives 3.47 pp. A different fixed-stratum arm-label reshuffle gives two-sided (papprox0.030) for the uncapped mean under exchangeability within the observed center/type cells and with the observed counts fixed. This is an exploratory sharp-null benchmark, not a reconstruction of the actual randomization blocks or the paper's bootstrap. The clipped-outcome sweep does not yield a result below 0.05 after a joint maximum-statistic correction over the eight tested caps.

These checks preserve the randomized mean reduction in monitored AF time. They neither show that exercise causes recurrence in any individual nor establish a difference in symptoms, stroke, or survival. The trial's separate quality-of-life outcome did not show an additional benefit at 12 months. No medical recommendation follows from this reanalysis.

## Reproduce

Obtain `NEXAFdata_primaryanalyses.dat` from the [authors' CC0 replication archive](https://doi.org/10.18710/9TOYYS), version 1. The [study protocol](https://doi.org/10.1136/openhrt-2024-003077) specifies recruitment-center and AF-type stratification. The scripts print aggregate results only; no participant records are included here. Three checks use different methods: pooled quantile trimming, a linear-fractional program, and exact-rational piecewise-linear allocation. The last independently brackets the stratified zero at 5.144349–5.144351% for these empirical marginals. That precision describes numeric verification only.

```sh
python nexaf.py NEXAFdata_primaryanalyses.dat
python verify_bounds.py NEXAFdata_primaryanalyses.dat
python verify_strata.py NEXAFdata_primaryanalyses.dat
```

Python 3 with NumPy, pandas and SciPy for the first two, standard library only for the last. See [aggregate output](results.txt). Independent AI-assisted reanalysis; not externally peer reviewed.
