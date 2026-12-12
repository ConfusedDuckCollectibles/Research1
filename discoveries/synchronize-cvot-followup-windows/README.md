# What the shorter follow-up window leaves out of the survodutide heart-safety trial

The [SYNCHRONIZE-CVOT trial](https://doi.org/10.1016/S0140-6736(26)02140-9) met its prespecified noninferiority criterion on a five-part cardiovascular endpoint: 136 first events among 3,671 people assigned to and receiving survodutide, versus 76 among 1,836 receiving placebo (adjusted hazard ratio 0.89, 95% CI 0.67–1.18; margin 1.65). The same paper's shorter, post hoc window showed a larger numerical advantage. **The reported counts and event rates identify where that difference went:** on the follow-up retained only by the broader analysis, the *observed crude rate* was 2.98 versus 2.78 first events per 100 person-years, in the opposite direction. Rounding of the source rates cannot reverse that descriptive contrast. It does not imply that stopping or interrupting treatment caused events.

## Reconstructing the nested windows

In the [published supplement](https://ars.els-cdn.com/content/image/1-s2.0-S0140673626021409-mmc1.pdf), Figure S4A and S4B (numbered page 44) report the endpoint counts and crude rates for the same treated population under two different follow-up windows. The statistical analysis plan, §6.8.1–3, defines a common start for these outcomes. Its shorter analysis ends follow-up no later than 28 days after a temporary stop or premature discontinuation. It also retains the usual earlier censoring limits. So the between-window difference includes time after temporary interruptions, potentially after treatment restarts, and should not be labeled simply time off medication.

If a table reports `E` first events and a rate `r` per 100 person-years, the implied time at risk is `100*E/r`. Subtract the shorter window from the broader one **within each arm and endpoint**. This subtracts both first-event counts and event-free time at risk. It does not subtract the fitted hazard ratios. The rounded rate interval is `r +/- 0.005`; using opposite ends of the two rate intervals gives a lower and upper bound on the implied extra person-time. The rate for that extra window inverts those bounds. These intervals account for printed-rate rounding only, **not sampling uncertainty**.

| Analysis window | Survodutide: first events | Placebo: first events | Survodutide: rate per 100 person-years | Placebo: rate per 100 person-years |
| --- | ---: | ---: | ---: | ---: |
| Broader treatment-regimen analysis | 136 | 76 | 2.15 | 2.42 |
| Shorter window | 78 | 57 | 1.78 | 2.32 |
| Time retained only by the broader window | 58 | 19 | 2.98 (rounding: 2.94–3.03) | 2.78 (2.73–2.83) |

The extra window accounts for about **31%** of active-arm and **22%** of placebo-arm observed person-time. It contains **43%** of the active-arm first events and **25%** of placebo first events. On a simple count-per-enrolled-patient scale, the narrower window had 9.80 fewer first events per 1,000 active-arm participants; events included only by the broader window add 5.45 per 1,000 to the active-minus-placebo contrast, leaving 4.35 fewer per 1,000. These are observed event counts, not two-year risks or estimates corrected for censoring.

The heart-failure component illustrates the same distinction. The shorter-window hazard ratio was 0.50 (0.26–0.96; post hoc), versus 0.76 (0.46–1.25) in the broader analysis. The extra window contains 22 versus 7 first heart-failure events and yields crude rates of about 1.12 versus 1.00 per 100 person-years. The lowest extra-window active-minus-placebo difference compatible with printing precision is about +0.018 per 100 person-years, **not** a confidence bound excluding no effect. See the scripts for the other endpoints. Component counts can overlap and cannot be added to recover the composite.

## Interpretation

The primary comparison and its noninferiority result stand. People contributing later follow-up after a treatment interruption are a group selected after randomization. The two arms also contribute different fractions of follow-up there. These aggregates cannot tell whether the contrast reflects treatment persistence, reasons for interruption, changes in health or background therapy, or chance. They cannot establish a stopping effect, a time-varying causal effect, or a benefit from staying on treatment. The practical point is that the larger numerical advantage in the shorter analysis is not corroborated across the time dropped by that analysis.

Replay using Python 3: `python calc.py` derives rational bounds by monotone inversion; `python crosscheck.py` independently checks each contrast by enumerating the printed-rate interval corners. Inputs are public aggregate numbers only. The adjusted model and participant-level data were not reproduced. AI-assisted research, not peer reviewed; not treatment advice.
