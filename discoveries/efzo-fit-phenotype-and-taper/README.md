# EFZO-FIT: what the lung-function subgroup and steroid-free snapshot do not establish

**Findings.** The 44-person subgroup behind the sponsor's reported +124 mL lung-function difference cannot be the same group as the 36 people labeled restrictive in the journal supplement. Also, in a sensitivity calculation using the sponsor's plotted marginal confidence bands, independent arm-level estimates imply a 95% half-width of at least about 150 mL for a change contrast, even under the most favorable within-arm correlations. Separately, the overall high-dose arm's week-48 steroid-free difference remains positive under every assignment of the published missing outcomes, but falls to **1.72 percentage points** under the least favorable assignment. None of this establishes benefit in the planned confirmatory trial.

## 1. Two definitions, two populations

[Culver et al.](https://doi.org/10.1016/S2213-2600(26)00283-3), Supplementary Table S3, list 13, 15, and 8 participants as restrictive across placebo, low, and high dose (36 of 264). The supplement's statistical analysis plan, section 3.4.3 (baseline and follow-up pulmonary characteristics), classifies restrictive using FVC z-score <−1.64 and FEV1/FVC z-score ≥−1.64. The [May 11 SEC-filed sponsor exhibit](https://www.sec.gov/Archives/edgar/data/1339970/000133997026000027/atyr-ex99_1.htm), slide 6, gives 44 restrictive participants and labels the subgroup baseline FVC ≤80% predicted and FEV1/FVC ≥0.7. As both analyses report 264 overall, at least eight of the 44 necessarily were not categorized restrictive in the published table, even if every published restrictive participant was included in the 44. The available margins do not identify the overlap or the number per plotted arm; the 44 is not the number in the two-arm contrast denominator. We did not find a placebo comparison for the 36 using the journal definition, and the +124 mL result cannot be assigned to that group.

The peer-reviewed all-phenotype week-48 contrast (Supplementary Table S6) was +15 mL (95% CI −77 to +108), using a repeated-measures model. This is not a valid comparator for an interaction test with the selected-group +124 mL: the models differ, the estimates share participants, and the arm-level counts and contrast covariance are not supplied for the subgroup. The proposed confirmatory trial changes selection, background therapy/taper policy and dosing interval as well as its primary endpoint. See the same exhibit slides 8–10 and the [sponsor's September-quarter filing](https://www.sec.gov/Archives/edgar/data/1339970/000133997026000081/atyr-20260930.htm).

### What can be read from the plotted bands?

Slide 6 plots separate nominal 95% bands around absolute FVC at baseline and follow-up, not the interval for change versus placebo. Pixel readout from the baseline and nominal day-351 columns puts the arm half-widths at approximately 91→210 mL for the drug arm and 79→181 mL for placebo. We use the sponsor's 124 mL label for the contrast (the graphic and rounded day placement are not a source of extra exact digits).

If these four widths use a common critical multiplier, the reverse triangle inequality gives a minimum width for each arm's own change estimate equal to the absolute difference of its two widths. With **independent arm-level change estimates**, the minimum half-width for their difference is the quadrature sum of those two minima (approximately 155–158 mL in two separate pixel strips, or at least 140 mL under a deliberately wider pixel-edge and axis-scale tolerance). This already exceeds 124 mL before any correction for subgroup selection. Even perfect positive baseline-to-follow-up correlation within each arm cannot fix that under arm independence.

This is a **conditional diagnostic**, not a recovered confidence interval or p-value. A pooled fit could correlate the arms, and neither the joint covariance nor exact critical values are given. The unrounded model contrast and its covariance are needed to distinguish a robust subgroup effect from a selected estimate. The full-cohort interval cannot fill that gap.

## 2. The week-48 steroid-free endpoint: missing-data bounds

Supplementary Table S4 gives 36/90 on placebo and 46/88 on high dose marked steroid-free, with 9 and 5 missing and counted as failures, respectively. The published randomized totals were 91 and 88. Allow every missing participant (including the one not included in the analyzed placebo arm) to take either status. The unadjusted randomized-arm difference is bounded by

```
lower = 46/88 − (36+9+1)/91 ≈ +1.72 percentage points
upper = (46+5)/88 − 36/91   ≈ +18.39 percentage points.
```

For low dose, 45/86 measured successes and 9 missing, with 89 randomized, yield about +0.01 to +24.48 points against the same placebo bounds. These are sharp completion ranges for **empirical** rates, not confidence intervals, adjusted effects or evidence of superiority. The primary dose endpoint missed; the sponsor's published nominal high-dose p-value for the snapshot is .0919. Also, Table S5 shows 24/87 high-dose versus 24/88 placebo participants had a post-taper rescue episode after day 85. The week-48 point-in-time direction cannot be read as a lower frequency of rescue episodes.

## Reproduce

- Sources: the [Lancet article](https://doi.org/10.1016/S2213-2600(26)00283-3), [publisher supplement](https://ars.els-cdn.com/content/image/1-s2.0-S2213260026002833-mmc1.pdf) (Tables S3–S7, and SAP), and [SEC exhibit slide JPEG](https://www.sec.gov/Archives/edgar/data/1339970/000133997026000027/atyr-ex99_1s6.jpg). We do not redistribute the sources.
- `python3 verify.py` independently enumerates missing-outcome counts and checks the graph reading from hand-transcribed edge locations, including edge tolerance. For a separate color-based digitization of the same chart, save the SEC JPEG as `chart.jpg` and run `python3 verify.py chart.jpg` (Pillow and NumPy needed only for this option). See `results.txt`.
- Public aggregate data only. This is not a reanalysis of individual trajectories, a treatment recommendation, or a peer-reviewed finding.
