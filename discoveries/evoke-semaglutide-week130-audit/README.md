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

The reanalysis abstract’s reported p = 0.0039 does not match a two-sided Welch calculation from either week-130 panel in the final publication. The measurements are approximate, but the direction and trial label are also evident without a test. A separate extraction from the publisher’s low-resolution figure and the investigators' plain-language redraw confirm the directions. The reanalysis points to a conference presentation; we have not established its exact inputs or what produced the reported p-value. This is a check of the **public abstract against the final public trial figure**, not a claim about how the author analyzed the underlying data.

Simple inverse-variance pooling of the displayed on-treatment observations gives a week-130 contrast of roughly +0.55 points (SE 0.47) and a week-156 contrast of +1.29 points (SE 0.72). These are exploratory arithmetic summaries of selected observations, not analyses of the full randomized groups. Across the two trials, just 1,715 of the 3,808 randomized participants contributed to the plotted week-130 values and 896 contributed at week 156. The initial database lock occurred when the last participant had the opportunity to reach week 104; the missing later values are not all dropouts. Neither nominal late comparison establishes a durable benefit, and testing several outcomes and visits adds another reason not to treat a nominal p-value as confirmation. For illustration, even limiting the multiplicity adjustment to this one outcome at the two late visits in both trials gives a Bonferroni-adjusted p of about 0.067 for the smallest nominal p above; that does not account for any other outcomes examined.

## Reproduce

Run `bash replay.sh` with Python, Pillow, NumPy, SciPy and curl. The code downloads and verifies the two publisher image assets, calibrates the high-resolution axes and extracts the error caps, computes the tests by two formulas, and separately checks the four week-130 marker centers in the low-resolution image. This folder does not redistribute the figures or include participant-level data.

- [Original Lancet trial report](https://doi.org/10.1016/S0140-6736(26)00459-9), Figure 3 and its on-treatment caption; [Supplementary appendix 2](https://ars.els-cdn.com/content/image/1-s2.0-S0140673626004599-mmc2.pdf), trial protocol and statistical analysis plans.
- [Hölscher reanalysis and data-availability statement](https://doi.org/10.1177/13872877261458402); the same trial name and p-value appear in [the PubMed abstract](https://pubmed.ncbi.nlm.nih.gov/42261705/).
- [Trial investigators’ plain-language summary](https://pmc.ncbi.nlm.nih.gov/articles/PMC13390525/), the page displaying the two trials side by side.
