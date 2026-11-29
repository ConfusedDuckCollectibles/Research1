# Checking the reported late semaglutide signal in EVOKE

**Bottom line:** An exploratory Alzheimer’s reanalysis reports a week-130 result at p=0.0039. Its public abstract, author-posted manuscript, and plotted error bars do not describe one reproducible result. Two digitizations of the author’s figure give a nominal p near 0.06 if the pictured bars are standard errors, as the caption says. That is a check on the reported statistic, not a new estimate of a drug effect.

## Trace the claim back to data

| Source | Week 130, daily function (ADCS-ADL-MCI) |
|---|---|
| [Hölscher, journal abstract](https://doi.org/10.1177/13872877261458402) | Attributes p=0.0039 to EVOKE. |
| [Hölscher, publicly posted manuscript, Results and Fig. 1](https://www.researchgate.net/publication/406490575) | Names EVOKE+ in the body and puts the significance star on EVOKE+ in the figure. Lists placebo n=433, semaglutide n=448. |
| [Original investigators’ CTAD slide deck, functional-decline panel](https://proinvestor.com/uploads/boards/130132_Symposium_4_Cummings_Jeffrey_V2_OH.pdf) | The presentation copy indexed on the web lists **semaglutide n=433 and placebo n=448** at EVOKE+ week 130, the opposite assignment. Its EVOKE counts are 460 and 492, respectively. |
| [Cummings et al., Lancet, Fig. 3](https://doi.org/10.1016/S0140-6736(26)00459-9), also reproduced on [slide 39 here](https://www.sfdmoten.se/wp-content/uploads/2026/04/Nilsson_Peter-M-SFD-Diabetes-och-demens-260416.pdf#page=39) | The later *on-treatment* figure uses different counts, 398 and 428 in EVOKE+ and 419 and 470 in EVOKE. The EVOKE week-130 daily-function mean is lower with semaglutide in that plot; the EVOKE+ mean is higher. These are observed groups, not the modeled 104-week estimand. |

The abstract/body mismatch is separate from the reversed CTAD count labels. The final trial paper uses a different analysis set, so its late counts should not be substituted into the conference-deck analysis.

## Reproduce the statistic two ways

**From the written numbers.** The author-posted Results give means 9.9 and 11.25 and label 6.6 and 7.5 as SEMs. With those values literally interpreted as SEMs, the Welch statistic is `1.35/sqrt(6.6²+7.5²) = 0.1351`, two-sided p=0.8925. If the printed values were *SDs* instead, nominal p is 0.00463 with the manuscript’s counts, or 0.00473 with the CTAD count labels. Those latter values are close to the reported p; rounding or unreported precision could explain some difference. A mislabeled SD would not by itself reconcile the figure. The analysis does not establish which unrounded inputs or method were actually used.

**From the displayed bars.** Fig. 1's caption identifies its error bars as SEMs. A Welch statistic from two independent displayed means is their distance divided by the root-sum-square of their two SEMs. In image coordinates, units cancel. Each error bar gives its mean by the midpoint and its SEM by half its height. The figure extracted from the author’s PDF yields centers 338.5 and 395.5 pixels and SEMs 20.5 and 22.5 px. The separately rendered [figure page](https://www.researchgate.net/figure/Scores-in-the-ADCS-ADL-MCI-tests-weeks-130-and-156-lower-scores-are-worse-Means-and_fig1_406490575) gives centers 354 and 414.5 and SEMs 22 and 23.5 px. They yield absolute statistics 1.873 and 1.879, and two-sided normal approximations 0.0611 and 0.0602. These are two renderings of the same result, not two trial replications.

If each visible endpoint is allowed to shift by ±4 pixels, upper-bound the gap by adding 8 px and lower-bound each SEM by subtracting 4 px (these extremes need not occur together). The resulting normal lower bounds on the two-sided p are 0.00874 and 0.00984; finite-df Student tails are no smaller. This sensitivity condition is about digitization, not sampling uncertainty, hidden endpoints, or a different estimand. It shows what cannot be reproduced *from the published figure on its stated scale*, not what a new analysis of individual records might find.

## Interpretation

The primary randomized endpoint was not met in either study. Results for the two-year CDR-SB change in the Lancet are −0.08 (95% CI −0.35 to 0.20) and +0.10 (−0.17 to +0.38). An illustrative inverse-variance common-effect combination using the rounded published interval widths is +0.01 (approximately −0.18 to +0.20); negative favors treatment. This does not test prevention, other drugs, formulations, or subgroups. At week 130 the conference slide shows 1,833 of 3,808 randomized participants contributing an observed functional score, the later on-treatment figure 1,715. The remainder should not all be called dropouts: cutoff, timing, treatment discontinuation, and availability can differ. Either observed comparison is conditioned on availability. The 2026 [published commentary](https://doi.org/10.1177/13872877261485580) already highlights the resulting selection concern. The added contribution here is the source-label and statistic-reproduction check. No finding about approved uses, individual treatment, or the overall biology is made.

## Replay and provenance

```sh
pip install scipy
python replay.py
```

The optional raster check also needs Pillow. Use Poppler `pdfimages -j` to extract the first graph from the [author-uploaded manuscript PDF](https://www.researchgate.net/profile/Christian-Hoelscher/publication/406490575_Semaglutide_showed_limited_improvements_in_patients_with_Alzheimer%27s_disease_Revisiting_the_evoke_and_evoke_clinical_trials/links/6a27e9da68552924bb0019da/Semaglutide-showed-limited-improvements-in-patients-with-Alzheimers-disease-Revisiting-the-evoke-and-evoke-clinical-trials.pdf); use the uncropped 850×655 image from the figure page for the second raster. Run `python replay.py first.jpg second.png`. The checked SHA-256s are `5c33297772e418d6b8e1f5bd185d842a5b949800845c20a2ad8c8750f5d85514` and `1e48a674b5058f4f70fe45485a2f7854aacd10155fe651d92b24f6da2c438089`. The default run from the endpoints does not require either image. Neither publication nor any slide/image is redistributed. Aggregate methods note, AI-assisted, checked November 29, 2026; not peer reviewed.
