# What EMPAVR does and does not rule out after valve replacement

**Finding.** The new EMPAVR randomized trial's CT result rules out treating the older Empire HF estimate of 9 g/m² as a *fixed* effect for this post-valve-replacement study, but does **not** establish a difference between the trials once both estimates' uncertainty is counted. Its symptom estimate is also more informative than a label of “not significant”: the reported interval excludes a five-point average improvement on the KCCQ-12 but includes a five-point worsening.

Sources: [EMPAVR results abstract, Sørensen et al., JAMA Cardiology (Dec. 2, 2026)](https://pubmed.ncbi.nlm.nih.gov/43123573/); [EMPAVR design, Statistical considerations](https://curis.ku.dk/ws/portalfiles/portal/546803929/1-s2.0-S0002870326000943-main.pdf); [trial registry, secondary outcome eight](https://clinicaltrials.gov/study/NCT06171802); [Empire HF imaging substudy abstract, Omar et al.](https://pubmed.ncbi.nlm.nih.gov/33404637/); [SUGAR-DM-HF, Lee et al., Table 2](https://www.ahajournals.org/doi/pdf/10.1161/CIRCULATIONAHA.120.052186#page=5).

## Compare effects rather than significance labels

The two comparators are the imaging studies named in EMPAVR's statistical rationale. Reorient all treatment contrasts so a positive value means greater reduction in indexed left-ventricular mass with empagliflozin. All numbers below are in g/m².

| Trial | Measurement and population | Estimate | Reported 95% interval |
|---|---|---:|---:|
| EMPAVR | CT after transcatheter valve replacement, six months | +2.03 | −1.61 to +5.67 |
| Empire HF substudy | Echocardiography in reduced-ejection-fraction heart failure, 12 weeks | +9.00 | +0.80 to +17.20 |
| SUGAR-DM-HF | MRI in reduced-ejection-fraction heart failure with diabetes or prediabetes, 36 weeks | +1.90 | −0.80 to +4.70 |

Recovering approximate standard errors from the published 95% intervals and treating the trials as independent gives an EMPAVR-minus-Empire contrast of **−6.97** (95% interval **−15.94 to +2.00**; two-sided p≈.128). The EMPAVR-minus-SUGAR contrast is **+0.13** (−4.43 to +4.69; p≈.955). All three marginal intervals overlap from +0.80 to +4.70; this intersection is descriptive, not a joint 95% interval. These are checks of the aggregate estimates, not a pooled treatment effect or a test that isolates valve replacement, imaging modality, follow-up, or patient mix as the cause of any difference.

The design paper describes a 30% effect assumption, not a prespecified absolute equivalence margin. To illustrate why the reference scale matters, 30% of the reported placebo group's descriptive 11.9 g/m² regression is 3.57 g/m², which is inside the adjusted EMPAVR interval. This conversion is not a formal ratio analysis or a reinterpretation of the design's target.

## Symptoms: direction and threshold matter

The KCCQ-12 contrast was **−1.33 points** (95% interval **−5.44 to +2.78**), with higher scores better. The registry mentions five points as a meaningful **change in score**. Using five points only as a transparent between-group benchmark, the published interval excludes +5 but not −5. The same summary gives an approximate **90%** interval of **−4.78 to +2.12** and would pass a conventional post hoc two-one-sided test with a symmetric ±5 margin (p≈.040). It would not justify a declaration of clinical equivalence: the registered meaningful within-score change is not a prospectively justified between-group equivalence margin, and this aggregate calculation does not reproduce the original model or tell how many people improved.

Fifteen of the 206 randomized participants lacked evaluable primary CT. This audit has no participant-level data and does not reconstruct those outcomes or re-estimate the treatment effect. It also does not contradict the separate [DapaTAVI trial](https://pubmed.ncbi.nlm.nih.gov/40162639/), which tested dapagliflozin and measured death or worsening heart failure over a year in a higher-risk population. Comparison of these results does not identify a mechanism for clinical events.

Run `python3 audit.py` to regenerate the calculations and last-digit rounding checks in `results.txt`.
