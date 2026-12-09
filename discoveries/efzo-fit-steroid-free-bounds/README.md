# EFZO-FIT: how robust was the steroid-free comparison?

**Missing records alone cannot reverse the direction of the week-48 steroid-free comparison in the randomized sample, but the lower-dose advantage can shrink to almost zero.** That does not establish a treatment benefit. The [EFZO-FIT randomized trial](https://doi.org/10.1016/S2213-2600(26)00283-3) did not meet its primary endpoint: for the higher dose, the adjusted difference in mean daily oral steroid change was **−0.73 mg/day** (95% CI **−2.21 to +0.75**).

## Restore every randomized participant

[Supplementary Tables S2 and S4](https://ars.els-cdn.com/content/image/1-s2.0-S2213260026002833-mmc1.pdf) give both the missing responses and the original allocation. Week-48 steroid-free responses were 36/90 on placebo, 45/86 at the lower dose, and 46/88 at the higher dose. The study classified missing responses as failures; S4 lists 9, 9 and 5 missing, respectively. The original allocation was 91, 89 and 88, so reinstating the four untreated participants adds one unknown to placebo, three to the lower dose, and none to the higher dose.

We exhaustively counted every assignment of steroid-free versus not steroid-free for the unknown outcomes. The treated analysis set includes participants with a post-baseline assessment. Differences are **unadjusted sample percentage points**, not confidence intervals.

| Contrast | Published analysis set, reassign missing | All randomized, also restore the four untreated |
|---|---:|---:|
| Higher dose minus placebo | +2.2727 to +17.9545 pp | **+1.7233 to +18.3941 pp** |
| Lower dose minus placebo | +2.3256 to +22.7907 pp | **+0.0123 to +24.4845 pp** |
| Higher dose minus lower dose | −10.5180 to +5.6290 pp | **−11.7722 to +7.3927 pp** |

At the least favorable lower-dose assignment, the comparison is 45/89 versus 46/91, only `1 / (89 × 91)` apart. These bounds hold the observed classifications fixed; they do not account for sampling uncertainty or errors in those classifications. The published adjusted steroid-free confidence intervals for both doses crossed zero. The week-48 endpoint also does not require 180 consecutive days without steroids. That separate exploratory analysis reported 33.0% versus 25.6% for higher dose versus placebo (hazard ratio 1.35, 95% CI 0.779–2.33).

## Do not substitute a different symptom endpoint

The [published analysis plan](https://ars.els-cdn.com/content/image/1-s2.0-S2213260026002833-mmc1.pdf), sections 3.5.2.2 and 3.5.3.8, distinguishes two combinations:

- **Steroid-free and stable lung symptoms:** the gated secondary endpoint required a KSQ-Lung questionnaire change greater than −3 points. The [sponsor’s public results slide](https://atyrpharma.gcs-web.com/static-files/86018182-4511-40db-9016-b138c59fdea9#page=8) reports OR **1.52** (95% CI **0.85–2.75**) for higher dose versus placebo.
- **Steroid-free and improved lung symptoms:** the exploratory endpoint required a KSQ-Lung increase of at least 8 points. The paper reports adjusted rates of **29.4% vs 14.7%**, OR **2.44** (95% CI **1.15–5.17**), nominal only. These are separate definitions, not interchangeable estimates of the same endpoint.

The higher-dose mean KSQ-Lung contrast was **+4.17** points (95% CI **+0.04 to +8.30**), so the estimate exceeds the paper’s **+2.1-point** between-group importance threshold but the interval does not establish that the effect clears it. The failed primary test blocked confirmatory interpretation of the endpoint hierarchy.

Run `python3 audit.py` to reproduce the exact bounds and compare with [results.txt](results.txt). The [inputs](inputs.json) come from aggregate tables, the published article, and the sponsor slide. No patient-level data were used.
