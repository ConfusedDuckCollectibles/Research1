# Does the late semaglutide result in Alzheimer’s reproduce?

**Not as reported.** An exploratory reanalysis named EVOKE in its abstract for a positive week-130 daily-function result. Its own figure and the Results section of its author-posted manuscript place that result in **EVOKE+**, the separate companion trial. The Results section’s printed numbers also do not reproduce its reported test when read as labeled. This is an audit of one secondary claim, not new evidence about how to treat Alzheimer’s disease.

## What the public record shows

The two randomized trials enrolled 3,808 people with early symptomatic Alzheimer’s disease. Neither met the planned primary outcome, change in cognition and function at week 104. The week-130 finding appeared in a later, exploratory paper and used an activities-of-daily-living scale; lower change scores mean more deterioration. EVOKE ([NCT04777396](https://clinicaltrials.gov/study/NCT04777396)) and EVOKE+ ([NCT04777409](https://clinicaltrials.gov/study/NCT04777409)) are separate records.

- **Trial label:** The [reanalysis abstract](https://pubmed.ncbi.nlm.nih.gov/42261705/) attributes the positive comparison at week 130 to EVOKE. Its [Figure 1](https://www.researchgate.net/figure/Scores-in-the-ADCS-ADL-MCI-tests-weeks-130-and-156-lower-scores-are-worse-Means-and_fig1_406490575) instead marks EVOKE+, and page 4 of the [author-posted accepted manuscript](https://www.researchgate.net/profile/Christian-Hoelscher/publication/406490575_Semaglutide_showed_limited_improvements_in_patients_with_Alzheimer%27s_disease_Revisiting_the_evoke_and_evoke_clinical_trials/links/6a27e9da68552924bb0019da/Semaglutide-showed-limited-improvements-in-patients-with-Alzheimers-disease-Revisiting-the-evoke-and-evoke-clinical-trials.pdf) names EVOKE+ in Results.
- **Test arithmetic:** The accepted manuscript gives means 11.25 and 9.9, spreads 7.5 and 6.6 labeled as standard errors (SEM), and group sizes 448 and 433. Under the stated two-sided Welch test, those inputs give *t* = 0.135 and *p* = 0.893, not *t* = 2.89 and *p* = 0.0039. The labeled SEMs also exceed the maximum mathematically possible for ordinary sample standard errors at those sample sizes on a change score bounded by −53 and +53. If the spreads are instead treated as standard deviations, Welch gives *t* = 2.839 and *p* = 0.00463. That makes a spread-label error plausible; it does not identify exactly what was calculated from the conference slides. The reported degrees of freedom (879) equal the pooled-variance formula and are not reproduced by Welch using the displayed inputs.
- **Independent check on the original trial publication:** In the trialists’ [published Figure 3](https://ars.els-cdn.com/content/image/1-s2.0-S0140673626004599-gr3_lrg.jpg), the week-130 observed comparison goes in opposite directions. Digitizing the figure gives approximately **−0.49** points in EVOKE (favors placebo) and **+1.61** in EVOKE+ (favors semaglutide) for semaglutide minus placebo. These are graph estimates, not patient records. Approximate unadjusted Welch values from the plotted standard-error bars are 0.46 and 0.018, respectively. The trial paper used different plotted participant counts from the reanalysis’s conference-based numbers, so this is a separate check of the pattern, not a replacement for the unreleased conference calculation.

## Follow-up: replay of the actual conference presentation

The sponsor's [CTAD slides, page 23](https://sciencehub.novonordisk.com/content/dam/sciencehub/global/en/congresses-and-scientific-publications/congresses/ctad2025/johannsen1/sliders/Symposium_4_Cummings_Jeffrey_V2_OH.pdf#page=23) are the specific source named in the accepted manuscript's Methods. They show different counts and somewhat different contrasts from the later Lancet figure above. We measured the line and error-bar coordinates directly from the original vector PDF and independently repeated the key EVOKE+ check on a Poppler-rendered image. The bars are reported as one standard error in the slides. These estimates retain the plotted sample and compare **semaglutide minus placebo**, so positive favors semaglutide.

| Trial | Week | Plotted semaglutide / placebo | Difference in mean change | Approximate two-sided Welch p |
| --- | ---: | ---: | ---: | ---: |
| EVOKE | 130 | 460 / 492 | −0.11 | 0.881 |
| EVOKE+ | 130 | 433 / 448 | +1.24 | 0.064 |
| EVOKE | 156 | 256 / 262 | +1.28 | 0.182 |
| EVOKE+ | 156 | 233 / 231 | +1.01 | 0.331 |

In **EVOKE+ at week 130**, the plotted means are approximately −6.73 and −7.97, and the standard errors are approximately 0.455 and 0.493. The raster check independently gives a difference of +1.24 and *p* ≈ 0.061. Using the vector line vertices rather than error-bar midpoints gives *p* ≈ 0.079. None recovers **0.0039**. The accepted manuscript's Results also assigns the counts 433 and 448 to placebo and drug, respectively; the slide explicitly assigns them the other way around. Fixing only the arm counts does not explain the reported test.

This closes the source-matching gap in the earlier audit. It does not replace the planned trial analyses, establish absence of any late effect, or identify how the reanalysis arrived at its numbers. At week 130 the displayed observations cover only **881 of 1,953 people randomized in EVOKE+**. The descriptive pooled week-130 contrast from these conference plots is +0.63 points (approximate 95% interval −0.34 to +1.60); it is not an intention-to-treat estimate. The result from the separate Lancet on-treatment plot remains an exploratory comparison.

**Replay the conference check.** Download the linked PDF as `ctad.pdf` alongside the scripts. Its SHA-256 is `f8e9a2a7a670b10eca6169e9f0a73f5d96556fc98611b20da0aa0c56a3efe8b0`. With PyMuPDF, NumPy, SciPy, Pillow and Poppler installed, run:

```sh
python3 ctad_geometry.py
pdftoppm -f 23 -l 23 -png -r 480 ctad.pdf check
python3 raster_check.py
```

Only the replay code is included, not the original slides. The article's principal randomized results are unchanged.

## Why this does not establish a late benefit

At week 130, the EVOKE+ figure plots 398 of 976 assigned semaglutide and 428 of 977 assigned placebo. The plotted comparison is for observed on-treatment data, not everyone assigned. In an illustrative completion where unplotted placebo participants average like plotted placebo participants, unplotted semaglutide participants averaging **2.71 points worse** than the plotted semaglutide group would erase the randomized-denominator difference. This calculation is not an estimate of those missing outcomes. The data do not separate administrative cutoff from informative missingness or give both calendar-eligible denominators. If the same, smaller cohort in each arm was eligible at week 130, the adjustment required to erase the difference could be substantially larger.

The direction disagrees between trials at week 130. A descriptive inverse-variance combination of the two plotted differences gives +0.54 points (approximate 95% interval −0.39 to +1.47), not an adjusted randomized comparison. In the [Lancet trial report](https://doi.org/10.1016/S0140-6736(26)00459-9), the week-104 model-based daily-function contrasts were −0.25 and −0.03; both intervals covered zero. The [statistical appendix](https://ars.els-cdn.com/content/image/1-s2.0-S0140673626004599-mmc1.pdf) distinguishes the planned estimands from the later plots and reports the pooled progression analysis (HR 0.97, 95% CI 0.87–1.08). This audit does not establish that all late effects are zero, or answer whether other compounds or prevention strategies work. A later [peer-reviewed commentary](https://pubmed.ncbi.nlm.nih.gov/42720565/) independently cautioned about the depleted extension cohorts; this note adds the trial-label and numerical checks.

## Reproduce

Run `python3 replay.py` (Python standard library only). It calculates the Welch test from the printed inputs, replays the chart digitization from pixel coordinates and checks direction using both marker centers and error-bar midpoints. The original images and documents are linked, not redistributed. Figure 3 JPEG SHA-256: `65ebc9d30823b34bbc9af0476f89b8d7d76b5632ec3a39ccb9ed8fc7f20b51cd`. Author-posted manuscript PDF SHA-256: `13fef2f0a605be06428a5d1c4643bc0e94c0f20cb855fb2a00f3de60c6f356a3`. Numerical t-tail output was cross-checked independently against SciPy.

*Research1 reproducibility note. Analysis and code prepared with AI assistance. The note has not been externally peer reviewed. No patient-level data were used.*
