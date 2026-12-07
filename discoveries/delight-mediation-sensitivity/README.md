# DELIGHT: a brain–heart mechanism is not determined by the trial

In [Kong et al.'s DELIGHT trial](https://pmc.ncbi.nlm.nih.gov/articles/PMC13813950/), older adults with hypertension and mild cognitive impairment were randomized to adaptive multidomain training or fixed-domain training. The adaptive program did not show superior global cognitive improvement on the primary endpoint. An exploratory brain-imaging analysis found several positive statistical mediation estimates. How much does that tell us about an actual pathway from training to brain changes to cognition or heart rate?

**Finding:** The publicly reported network and cognitive statistics can be matched by models in which the brain measure has a **positive, zero, or negative causal pathway** to cognition. For the three nominally supported pathways, the positive point estimates can be reduced to zero by a mediator–outcome residual correlation of about **0.35–0.42** in a standard linear sensitivity model. This is not an estimate that such confounding occurred; it shows exactly which scientific assumption the mediation interpretation requires. The study's heart-rate findings were correlations, not a randomized test of a brain-to-heart pathway.

## What randomization did establish

- For the [registered cognitive responder endpoint](https://clinicaltrials.gov/study/NCT05704270), the observed contrast was 13/101 versus 17/103, or **−3.63 percentage points** (adaptive minus fixed). Assigning the seven and six missing statuses in every possible way gives crude full-randomized-denominator differences from **−9.06 to +2.92 points**. This is a sharp completion range for the trial counts, **not** a population confidence interval or a replacement for the study's adjusted/imputed analysis.
- The paper's Table 2 reports an adjusted **between-group** processing-speed change of **+0.02** points (95% CI −0.34 to +0.37). An improvement reached significance within the adaptive arm and not within the fixed arm; that alone is not evidence of a comparative advantage.
- A lower observed heart-rate change **relative to fixed training** is supported by the exploratory comparison (−2.85 bpm at 12 weeks, 95% CI −5.19 to −0.52). It is not evidence that heart rate declined in the adaptive arm: Appendix Table S38 gives **+0.34 bpm** with adaptive training and **+3.20 bpm** with fixed training. The 24-week heart-rate differences did not meet the paper's adjusted significance criterion. The diastolic pressure contrast is distinct and remained at 24 weeks. These are measurements, not cardiovascular event outcomes.

## Reconstructing the imaging sensitivity

The trial had 217 randomized participants; 43 completed baseline MRI, and 32 (16 per arm in Appendix Table S8) completed the relevant paired scans. The network tests compared changes between arms. Both the mediator (functional connectivity, FC) and the outcome (MoCA) were then measured as changes **over the same baseline-to-week-12 interval**. The analyses selected network pairs before testing downstream associations. The supplement shares summary tables, but individual imaging data and analysis code require an access agreement; none were used here.

For the simple single-mediator linear specification described in the paper, standardize assignment (T), FC change (M) and MoCA change (Y) to unit variance. Write (a=r_{TM},c=r_{TY},r=r_{MY}). The two-group change test gives (a=sqrt{F/(F+30)}), with the observed positive sign. The adjusted association of (M) with (Y) in units of their original standard deviations is (b=(r-ac)/(1-a^2)). The ratio of the reported indirect and total effects equals (ab/c), which identifies (c) from the reported (F,r), and effect ratio for this reconstruction. The four estimates of the same (c) range from 0.108 to 0.115, consistent with rounded inputs; they are not separate estimates from new data.

Consider the residual correlation threshold
[
ho_*=rac{r-ac}{sqrt{(1-a^2)(1-c^2)}}.
]
This is the correlation between residual FC and residual MoCA after accounting for assignment. In the standard [linear mediation sensitivity model](https://doi.org/10.1037/a0020761), it is the correlation between structural errors that allows the causal FC-to-MoCA coefficient to be zero.

| FC pair | Reported indirect MoCA effect | Residual correlation allowing zero pathway | Example correlation reversing the pathway to equal negative magnitude |
|---|---:|---:|---:|
| VAN–DAN | +0.71 | 0.347 | 0.594 |
| VAN–ECN | +1.17 | 0.422 | 0.681 |
| ECN–EMN | +1.07 | 0.408 | 0.666 |
| VAN–EMN | +0.81, not significant | 0.358 | 0.609 |

These values are approximate, use published rounded summaries, and are point-estimate diagnostics, not confidence limits. The reconstruction assumes the unadjusted, no-interaction linear mediation specification on the common complete-imaging subset. A sensitivity analysis of the actual bootstrap interval would require the original data. The VAN–DAN network change also ceased to meet the paper's threshold after excluding five high-motion scans (supplementary Table S35); this does not by itself refute the other associations.

### Explicit observationally equivalent models

Let (M=aT+U), (Y=cT+bU+eta), with (U,eta) independent of randomized (T) and each other, and their variances chosen to match the reconstructed moments. For **any** structural causal coefficient (B), the same observed equation can be written
[
Y=(c-aB)T+B M+(b-B)U+eta.
]
These models give identical observations (not just identical correlations) under either randomized assignment, but interventions setting (M) have effect (B). The supplied synthetic check constructs positive, zero and equally negative examples with the same trial-summary moments. No participant records are reconstructed. Random assignment helps identify the effect of the assigned program, but it does not randomize the mediator.

## Why this matters for the brain–heart claim

A [company announcement](https://www1.hkexnews.hk/listedco/listconews/sehk/2026/1120/2026112000007.pdf) describes the imaging change as a mechanism linking the training to cardiac effects. The paper's formal endpoint for the mediation analyses was **MoCA**, not heart rate. Its FC–heart-rate regressions were observational associations. A shared response to the intervention, a cardiovascular influence on the imaging signal, or a genuine neural-to-cardiac effect could each contribute. Independent research shows that [fluctuations in cardiac rate can affect resting-state BOLD signal](https://pmc.ncbi.nlm.nih.gov/articles/PMC2128785/); that does not establish artifact in DELIGHT. A decisive replication would prespecify the pathway, measure the proposed mediator before the downstream outcomes, capture physiology during scanning, and validate with a design that helps separate the mediator from other responses to assignment.

## Reproduce

Run `python replay.py` and `python check_witness.py` (standard library only). See [output](results.txt). Primary inputs: [published article and public supplements](https://pmc.ncbi.nlm.nih.gov/articles/PMC13813950/#appsec1), especially main Table 2 and Supplementary Tables S8, S20, S33, S35, and S38. The code uses only aggregate published values and synthetic rows, not restricted trial records.

Independent AI-assisted reanalysis; not externally peer reviewed. This is not medical advice.
