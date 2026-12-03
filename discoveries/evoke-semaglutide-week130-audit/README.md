# The week-130 semaglutide claim does not match the published trial figure

A published reanalysis reports a week-130 difference on a measure of everyday function and names **evoke**. In the original trial report’s Figure 3, the week-130 comparison that favors semaglutide is in **evoke+**, not evoke. In evoke, the observed difference goes the other way. The original trials’ conclusion is unchanged: oral semaglutide did not slow progression at the prespecified 104-week analysis.

## Reconstructing the published figure

The outcome is the ADCS-ADL-MCI score. More negative change means more loss of everyday function. Approximate figures below come from the original Lancet chart’s markers and the error bars that its caption identifies as standard errors. The difference is the semaglutide mean minus the placebo mean.

| Trial and week | Semaglutide mean ± SE (n) | Placebo mean ± SE (n) | Difference | Approx. unadjusted Welch p |
| --- | ---: | ---: | ---: | ---: |
| evoke, 130 | −8.39 ± 0.46 (419) | −7.90 ± 0.48 (470) | −0.49 | 0.458 |
| evoke+, 130 | −6.29 ± 0.46 (398) | −7.91 ± 0.49 (428) | +1.61 | 0.017 |
| evoke, 156 | −9.71 ± 0.71 (227) | −11.00 ± 0.71 (248) | +1.29 | 0.200 |
| evoke+, 156 | −7.60 ± 0.75 (208) | −8.90 ± 0.75 (213) | +1.30 | 0.223 |

The reanalysis abstract’s reported p = 0.0039 does not match a two-sided Welch calculation from either week-130 panel in the final publication. The measurements are approximate, but the direction and trial label are also evident without a test. A separate extraction from the publisher’s low-resolution figure and the investigators' plain-language redraw confirm the directions. The follow-up below also checks the original conference slide, a different set of observations, and the inputs printed in the author-posted manuscript.

Simple inverse-variance pooling of the displayed on-treatment observations gives a week-130 contrast of roughly +0.55 points (SE 0.47) and a week-156 contrast of +1.29 points (SE 0.72). These are exploratory arithmetic summaries of selected observations, not analyses of the full randomized groups. Across the two trials, just 1,715 of the 3,808 randomized participants contributed to the plotted week-130 values and 896 contributed at week 156. The initial database lock occurred when the last participant had the opportunity to reach week 104; the missing later values are not all dropouts. Neither nominal late comparison establishes a durable benefit, and testing several outcomes and visits adds another reason not to treat a nominal p-value as confirmation. For illustration, even limiting the multiplicity adjustment to this one outcome at the two late visits in both trials gives a Bonferroni-adjusted p of about 0.067 for the smallest nominal p above; that does not account for any other outcomes examined.

## Follow-up: reconstructing the actual conference slides

We found the [investigators' official CTAD 2025 slide deck](https://sciencehub.novonordisk.com/content/dam/sciencehub/global/en/congresses-and-scientific-publications/congresses/ctad2025/johannsen1/sliders/Symposium_4_Cummings_Jeffrey_V2_OH.pdf#page=23), the source named in the [reanalysis author's publicly posted manuscript](https://www.researchgate.net/publication/406490575_Semaglutide_showed_limited_improvements_in_patients_with_Alzheimer%27s_disease_Revisiting_the_evoke_and_evoke_clinical_trials). The conference plot and the later Lancet plot use different sets of observations. They should not be treated as interchangeable. The conference source still does **not** reproduce the abstract's two-sided p = 0.0039.

| CTAD week-130 plot | Semaglutide change ± SE (n) | Placebo change ± SE (n) | Semaglutide minus placebo | Approx. unadjusted Welch p |
| --- | ---: | ---: | ---: | ---: |
| evoke | −8.405 ± 0.532 (460) | −8.295 ± 0.507 (492) | −0.110 | 0.881 |
| evoke+ | −6.655 ± 0.456 (433) | −7.901 ± 0.494 (448) | +1.246 | 0.064 |

The numbers above come from error-bar vector coordinates, not an eyeballed rendering. In a sensitivity check that increases the favorable difference by 0.05 points and decreases each displayed SE by 0.05 points, even the corresponding normal-tail p-value is above 0.03. This is arithmetic on published conference summaries, not a rerun of the prespecified model.

The [published abstract](https://pubmed.ncbi.nlm.nih.gov/42261705/) identifies evoke. The Results paragraph of the **author-posted manuscript** instead identifies evoke+, but assigns the conference counts 433 and 448 to placebo and drug, respectively. Slide 23 assigns **433 to semaglutide** and **448 to placebo**. Taking the manuscript's printed means and quantities labeled SEM literally gives two-sided p ≈ 0.893. Treating those quantities instead as SDs gives p ≈ 0.0046, much closer to the reported value, but the stated inputs do not tell us how the author obtained the exact p-value; rounding or unreported inputs could affect that comparison. We have not verified the full text of the publisher's version against the author-posted manuscript.

A separate sentence in that manuscript describes conversion to dementia as 75% versus 100%. On [conference slide 24](https://sciencehub.novonordisk.com/content/dam/sciencehub/global/en/congresses-and-scientific-publications/congresses/ctad2025/johannsen1/sliders/Symposium_4_Cummings_Jeffrey_V2_OH.pdf#page=24), near-77% and 100% are the final drawn values **after** the printed 156-week tick. At the tick itself the curves read about 62.3% and 63.4%. The raw event fractions were 717/1,369 (52.4%) and 757/1,377 (55.0%); these raw fractions do not adjust for censoring. The investigators' pooled time-to-event estimate was HR 0.96 (95% CI 0.86–1.06). The tail values do not establish a quarter reduction in conversion.

Missing later measurements matter regardless of the p-value. For illustration only, if missing assigned-arm outcomes could be completed and the missing semaglutide group averaged 1.135 points worse than its observed mean while the missing placebo group averaged 1.135 points better than its observed mean, that would erase evoke+'s 1.246-point observed conference contrast. This is a sensitivity example, not an imputation or an estimate for those participants. Nothing here changes the randomized trials' prespecified negative result or settles prevention in a different population.

Replay with `python conference_replay.py` (Python standard library). To independently extract the coordinates and the week-156 curve values from the pinned official PDF, download it using the link above and run `python conference_replay.py --pdf ctad.pdf` with PyMuPDF installed. The numerical t-tail integration also checks against SciPy when installed. No third-party figures or participant-level data are redistributed. This is an AI-assisted public-data audit, not an externally peer-reviewed analysis.

## Reproduce

Run `bash replay.sh` with Python, Pillow, NumPy, SciPy and curl. The code downloads and verifies the two publisher image assets, calibrates the high-resolution axes and extracts the error caps, computes the tests by two formulas, and separately checks the four week-130 marker centers in the low-resolution image. This folder does not redistribute the figures or include participant-level data.

- [Original Lancet trial report](https://doi.org/10.1016/S0140-6736(26)00459-9), Figure 3 and its on-treatment caption; [Supplementary appendix 2](https://ars.els-cdn.com/content/image/1-s2.0-S0140673626004599-mmc2.pdf), trial protocol and statistical analysis plans.
- [Hölscher reanalysis and data-availability statement](https://doi.org/10.1177/13872877261458402); the same trial name and p-value appear in [the PubMed abstract](https://pubmed.ncbi.nlm.nih.gov/42261705/).
- [Trial investigators’ plain-language summary](https://pmc.ncbi.nlm.nih.gov/articles/PMC13390525/), the page displaying the two trials side by side.
