# The short-term thoracoscopic pain signal survives missing outcomes; durability is unresolved

The [ROCKet trial](https://doi.org/10.1016/S0140-6736(26)01764-2) did not establish an overall benefit of perioperative ketamine against persistent pain or death at three months across major surgeries. Its video-assisted thoracic surgery (VATS) subgroup and a [separate VATS trial of esketamine](https://doi.org/10.1016/j.bja.2026.08.039) nevertheless have similar early point estimates. An exact aggregate reanalysis separates what is robust to missing follow-up from what cannot be concluded about durability or a surgery-specific effect.

## Sources

* Peyton et al., ROCKet, [article abstract](https://pubmed.ncbi.nlm.nih.gov/43132082/) and [published supplement](https://ars.els-cdn.com/content/image/1-s2.0-S0140673626017642-mmc1.pdf), Tables S7, S9, S11a/b, S14, S15a/b, S17 and Figure S1. Supplement SHA-256: `53f1cfbe10d0c5553fed1452143e058f6113db678172d9b816e13a5bd62ebc5d`.
* Wang et al., [British Journal of Anaesthesia article](https://escholarship.org/uc/item/8nq691md), Tables 3–4 and trial flow diagram. Its primary definition was pain on coughing at three months; this differs from ROCKet's adjudicated composite of pain or death, and the two treatments were not compared head-to-head.

## What survives the missing-outcome test?

| Published observed cases | Treatment | Placebo | Unadjusted difference |
|---|---:|---:|---:|
| ROCKet VATS pain or death at 3 months | 57/278 | 70/256 | −6.84 pp |
| ROCKet VATS pain or death at 12 months | 45/277 | 46/255 | −1.79 pp |
| Wang VATS pain on coughing at 3 months | 61/414 | 88/416 | −6.42 pp |

Table S14 of ROCKet identifies **549 VATS participants in the efficacy cohort**, counting both the death and the no/missing-death strata. The reported follow-up denominators bound the exact arm sizes to 278–293 in the ketamine arm and the remainder in the placebo arm. Enumerate every compatible split and assign every unresolved binary outcome either event or non-event, independently by time. The 62,016 aggregate completions give:

* **Three months: −10.86 to −2.77 percentage points** (ketamine minus placebo). In this surgery cohort, the direction survives every assignment.
* **Twelve months: −6.69 to +2.85 points.** The direction is not identified.
* **Change in the difference, 12 months minus 3 months: −1.36 to +10.77 points.** The apparent fading in the observed counts is not itself robust to missingness. This is a comparison of group risks, not a claim about any individual's pain trajectory.

These ranges are arithmetic bounds on the cohort's descriptive risks, **not confidence intervals**. Selection into the surgery efficacy set, outcome measurement, sampling variation, multiplicity, and lack of arm-level individual transitions are not removed. In Wang's trial, the direction at three months also survives every assignment to the 21 and 22 missing outcomes among the 435 and 438 people in the modified analysis cohort (−11.09 to −1.24 points). It does **not** survive the same unrestricted exercise extending to all 457 randomized per arm, which also includes pre-surgery exclusions (−14.88 to +3.50 points). No one-year outcomes were reported in that trial.

## What is not established

* **Preferential benefit in VATS.** In ROCKet, the observed difference outside VATS was −1.35 points. The unadjusted interaction between treatment and VATS versus other surgery is −5.49 points, p=0.161; the published multi-category surgery interactions are p=0.33 on the risk-ratio scale and p=0.38 on the risk-difference scale. An apparent benefit in a subgroup is not itself evidence of differential benefit. We do not pool unlike endpoints across studies.
* **Durable benefit or established harm.** ROCKet's covariate-adjusted 12-month severe-pain secondary estimate in S9 was +1.8 points (reported interval +0.2 to +3.5); the complete-case adjusted estimate in S7 was +1.0 points (−0.3 to +2.4). It is exploratory. Combining severe pain and death gives 220/2327 versus 186/2298 on observed outcomes. With the efficacy denominators, 33 of the 107 unresolved placebo outcomes would reverse that crude contrast if none of the 99 unresolved ketamine outcomes were events. This is a tipping point, not an estimate of missing outcomes.
* **An exact adjusted absolute effect across all thoracic surgeries.** Figure S1 and Table S11b print −8.6 points (−14.0 to +1.2), while S11a's risk-ratio interval for the same combined subgroup excludes 1. The printed absolute interval is not centered on the estimate, unlike the individual surgery rows; it was checked visually in the publisher PDF. We do not infer a corrected endpoint, and do not treat a ratio interval as an absolute one.

Replay with `python3 bounds.py`. The full enumeration and independent extremum formula agree. Exact two-sided tests on the observed counts were also checked with SciPy. This is an AI-assisted reanalysis of public aggregate data, not clinical guidance; it has not been externally peer reviewed.
