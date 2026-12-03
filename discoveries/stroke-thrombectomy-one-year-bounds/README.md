# Did the thrombectomy benefit grow between 90 days and one year?

Three randomized large-core stroke trials show more functional independence at one year with thrombectomy. In these trials, the direction of that one-year result survives every assignment of the missing outcomes. The same data do not pin down whether the benefit grew after 90 days. They also put a lower bound on how many people would have to die under thrombectomy but live under usual care if the entire independence difference came from changing who survives.

## Hold the trials and the outcome fixed

We used three trials with both horizons and an extractable one-year breakdown. Independence is modified Rankin Scale (mRS) 0–2. “Known” means assessed for this endpoint, including known deaths. Each row lists thrombectomy first. The denominators are the studies' efficacy populations; TESLA and ANGEL-ASPECT excluded two and one randomized people, respectively, from those populations.

| Trial | Efficacy population | 90 days, independent/known | One year, independent/known | Deaths in one-year tabulation |
| --- | ---: | ---: | ---: | ---: |
| ANGEL-ASPECT | 230 / 225 | 69/230 vs 26/225 | 65/214 vs 36/211 | 67 / 56 |
| SELECT2 | 178 / 174 | 36/177 vs 12/171 | 40/170 vs 9/159 | 77 / 83 |
| TESLA | 152 / 148 | 22/151 vs 13/146 | 34/144 vs 9/133 | 62 / 62 |

Sources: ANGEL-ASPECT [90-day report](https://doi.org/10.1056/NEJMoa2213379) and [one-year report](https://pubmed.ncbi.nlm.nih.gov/40854041/); SELECT2 [90-day report](https://doi.org/10.1056/NEJMoa2214403) and [one-year report](https://doi.org/10.1016/S0140-6736(24)00050-3) Table 3; TESLA [90-day report](https://jamanetwork.com/journals/jama/fullarticle/2823962) and [one-year report](https://jamanetwork.com/journals/jama/fullarticle/2852448). We use the original ANGEL-ASPECT 90-day arm totals, rather than pairing the same numerators with the one-year denominators printed in the later abstract. For TESLA we use the explicit 0–2 endpoint, also stated in the results text; the control category rows 0–2 add to eight instead of nine, so using nine is conservative for the one-year difference and the minimum needed mortality reversal.

The [May 2026 review](https://doi.org/10.3389/fneur.2026.1776595) juxtaposed relative risks from different mixes of trials and interpreted their difference as evidence of continued gains. In particular, SELECT2's Figure 3B entries divide 40 and 9 by 178 and 174, even though 23 outcomes are absent from the original 170 and 159 denominators. Those entries implicitly count missing outcomes as not independent. Our analysis does not assume that, nor is it a recalculation of the review's model. It uses the same three trials for both horizons and weights each trial by its efficacy-population share (1,107 total).

| Quantity | Range allowed by the reported margins |
| --- | ---: |
| One-year treatment advantage in independence | +6.91 to +20.67 percentage points |
| Change in that advantage from 90 days to one year | −6.81 to +8.22 percentage points |
| One-year relative risk divided by 90-day relative risk | 0.561 to 1.396 |

For example, if every missing observation is counted as not independent at both times, the advantage widens by 1.59 percentage points. Leave that completion unchanged except for three missing one-year control patients per trial counted as independent, and it narrows by 0.05 points. These are two feasible completions of the published marginal counts, not imputations of what happened. They do not imply that the observed evidence for improvement is wrong. They show what cannot be decided from these counts without assumptions about missingness or additional data.

## What would a survival-only explanation require?

Consider people who would live for a year either way. Suppose none of them would be dependent under control but independent with thrombectomy. Then someone who would be alive and dependent under control must either still be dependent or be dead with thrombectomy. Therefore the excess of dependent survivors under control over dependent survivors under treatment gives a lower bound on the fraction who would survive only under control. The same bound holds under the weaker assumption of no *net* improvement in independence among people who would survive either way: any dependent-to-independent gain in that group can be offset by independent-to-dependent losses, which cannot reduce the treated-dependent total on net.

Even counting every missing treated outcome as alive and dependent and giving the control arm no additional dependent survivors, that minimum is **10.28%** in ANGEL-ASPECT, **4.24%** in SELECT2, and **5.05%** in TESLA. The fixed-trial-mixture minimum is **6.94%**. Explicit three-by-three synthetic allocations attain these bounds and demonstrate that the aggregate counts alone cannot rule out the explanation. These numbers are logical thresholds calculated from empirical arm margins, not estimates of deaths caused by thrombectomy and not confidence intervals. The observed net death rates can look similar even in a hypothetical model in which treatment saves some people and shortens survival for others.

## Reproduce

Run `python3 verify.py` (standard library only). It uses exact fractions, enumerates allowed dependent-survivor totals for each trial and checks synthetic allocations against the published margins. `independent.py` independently recovers the mortality-reversal minima and temporal bounds using linear programming (NumPy and SciPy).

This is an aggregate sensitivity analysis prepared with AI assistance and checked computationally. It uses three trials, not all trials or individual participant data, and has not received external peer review. It is not treatment advice or a basis to infer how any patient would have fared under the other treatment.
