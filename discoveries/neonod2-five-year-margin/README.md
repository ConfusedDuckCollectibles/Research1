# NEONOD2: what the interim results can establish

**The December 2026 preliminary results do not establish the original five-year noninferiority target.** The public conference report compares three nonrandomized pathology groups using a recurrence-free survival log-rank test. The original design instead specified a 70% five-year disease-free survival null in the experimental group, including death, with 80% as the design alternative. From the photographed curve, the experimental group's displayed four-year recurrence-free survival is approximately 81%. Even under the most favorable possible allocation of seven recurrences and one separately reported death, that curve is not precise enough to clear a 70% one-sided lower limit under a standard log–log Greenwood calculation. That is a calculation about the public interim curve, not the registered five-year analysis.

## What answers changed between documents

| | Original design and registry | December 2026 conference report |
|---|---|---|
| Endpoint | Five-year disease-free survival after surgery; death for any reason included | Interim recurrence-free survival; the abstract does not fully specify death or other DFS events within that curve |
| Statistical question | Experimental-group null of 70% five-year DFS; one-sided 5% level; target power 80% at 80% DFS | Three-group omnibus log-rank P=.212 in the intention-to-treat analysis; no reported fixed-margin test or lower confidence bound |
| Groups and follow-up | About 130 experimental patients within a planned cohort of 850, with at least five years of follow-up in the design paper; registry says the third group is not used in inferential comparisons with the other two | 81 experimental, 346 standard, 111 control; overall median follow-up 25 months |
| Identification | Nonrandomized; nodal pathology defines the groups | Same design; compares two cohorts **both omitting dissection** at different nodal stages, and a higher-disease cohort receiving dissection and nodal radiation |

The three-group result is useful descriptive evidence, but a nonsignificant equality test neither demonstrates noninferiority nor identifies the effect of omitting rather than performing dissection in otherwise comparable patients with residual micrometastases. The study's press release itself notes that longer follow-up is necessary. We found no publicly accessible amended statistical analysis plan explaining whether or how the five-year analysis changed; this note makes no claim about an unpublished plan.

## Independent check: an optimistic precision bound

We read panel A of the public photograph of the investigators' slide, not patient records. Manually reading the horizontal grid and checking separately with RGB profiles yields an approximate terminal experimental-group value near 0.81. Profile estimates across the flat blue tail near four years span 0.807–0.812; the illustration allows a higher 0.818 as a sensitivity value, **not** an image confidence interval. The chart stops just past the 48-month gridline and has no numeric at-risk table or interval bars. The published count is seven recurrences and one death in the 81-person experimental cohort. We show the bound for seven events and also for eight as the most generous recurrence-or-death count, if those are the only events counted on that curve and the person who died did not already recur. If the curve includes other event types not reported in the abstract, this event ceiling does not apply.

| Approximate point estimate | Maximum one-sided 95% log–log Greenwood lower limit, 7 events | Same, 8 events |
|---|---:|---:|
| 0.812 | 0.6786 | 0.6890 |
| 0.818 | 0.6879 | 0.6981 |

Getting the best-case lower limit above 0.70 by this method would require a point estimate above approximately **0.8257** with seven events, or **0.8192** with eight events. These are optimistic bounds on the lower limit, not estimated confidence intervals, and do not assume observation through year five. Replacing the interval transformation or assuming a parametric survival model can change the exercise. For example, an ordinary normal interval on the original survival scale is not bounded by these log–log limits. The original paper did not prescribe the illustrated log–log interval as its decision rule.

### Derivation

Let the Kaplan–Meier estimate be S and the number of events through that time be E. For risk set Y_i and tied event count d_i, write x_i = −log(1 − d_i/Y_i), H = −log(S), and Greenwood's sum G = sum d_i/[Y_i(Y_i − d_i)]. The contribution of time i is 4 sinh²(x_i/2)/d_i. Splitting tied steps into successive single-event factors and then using Jensen's inequality gives
`G >= 4 E sinh²(H/(2 E))`.
For the split-factor proof, the tied risk set's single-event contributions telescope:
`sum_{j=0}^{d_i-1} 1/[(Y_i-j)(Y_i-j-1)] = d_i/[Y_i(Y_i-d_i)]`.
The factors multiply to the same KM survival step. Jensen on all E individual log factors then proves the bound without assuming no ties. Plug the lower bound for G into `exp(-H * exp(z_0.95 * sqrt(G) / H))`. This gives the largest possible lower limit under the model, allowing continuous equal log steps even if no actual integer risk sets attain them.

For comparison only, with *all* 81 people observed at five years and an exact binomial model against 70%, at least 64/81 would need to be event-free (one-sided P=.0462; 63/81 gives .0770). The actual censored data cannot be treated as this experiment.

## Replay and sources

Run `python replay.py` for the numerical bounds and complete-follow-up illustration. For the optional image replay, download [the original-size public slide photograph](https://pbs.twimg.com/media/HZM8FvbWUAA3Sok.jpg?name=orig) and run `python replay.py --image HZM8FvbWUAA3Sok.jpg` (Pillow required). The photograph is not redistributed. A separately run SciPy convex minimization reproduced the analytic variance floor, and SciPy's binomial-tail evaluation independently verified the count threshold.

- [Published design, sections 3.3–4](https://doi.org/10.1016/j.conctc.2019.100496) and [public design PDF](https://fondazionehumanitasricerca.it/wp-content/uploads/2020/08/PAPER_NEONODE2.pdf).
- [Trial registry, NCT04019678](https://clinicaltrials.gov/study/NCT04019678), [machine-readable public record](https://clinicaltrials.gov/api/v2/studies/NCT04019678).
- [Investigator abstract GS2-4 at the San Antonio Breast Cancer Symposium](https://sabcs.org/events/2026/general-session-2-2/) and [AACR release](https://www.aacr.org/about-the-aacr/newsroom/news-releases/axillary-dissection-may-be-safely-omitted-in-breast-cancer-patients-with-micrometastases-after-neoadjuvant-chemotherapy/).

This is an AI-assisted, aggregate-only audit, not externally peer reviewed. It does not estimate comparative treatment effects, provide clinical advice, or establish that the original analysis will fail at maturity.
