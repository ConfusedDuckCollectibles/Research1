# One trial, two accounts of the sex difference

The 13-year NordICC report in *The Lancet* says that the colorectal cancer incidence effect differed between men and women with an interaction p-value below 0.0001. Its Discussion says the difference was not statistically significant. The two statements appear to concern the same comparison, and the referenced supplementary tables do not report an interaction test. Using the trial's own published numbers, we can rule out the printed p-value for two ordinary 13-year comparisons, without reconstructing any participant records.

**This does not change the trial's overall incidence or mortality results and is not a screening recommendation.** It is a reproducible check of one reported subgroup claim.

## What the published numbers permit

The report's Figure 3 and Appendix Table S2 give 13-year colorectal cancer risks of 1.69% versus 2.19% for men, and 1.24% versus 1.43% for women (invitation versus usual care). A larger point estimate for one group does not itself show that the groups respond differently.

| Comparison of the invitation effect in men vs. women | Range compatible with reported rounding | Smallest two-sided Wald p-value allowed by our bounds |
|---|---:|---:|
| Ratio of the two risk ratios | 0.878640 to 0.901370 | 0.286849 |
| Difference of the two risk differences | −0.330 to −0.290 percentage points | 0.081212 |

The last column applies to **unadjusted Kaplan–Meier estimates with independent-cell Greenwood variances**. These are lower bounds for those tests, not estimates of the authors' p-value and not confidence intervals. They are not bounds for every possible time-to-event test, randomization model, joint bootstrap, or adjusted estimand. The article may have used a different comparison; we did not identify it in the published methods or appendix.

## Reproduction and derivation

Run `python3 replay.py` (standard library only). The script uses the four annual at-risk/censored rows from Figure 3C/D and checks that the implied events sum to the article's four published event counts. [Expected output](results.txt).

Within a year with starting risk set N, E events and C censors, moving a censor from after an event to before it lowers the event's Kaplan–Meier survival multiplier and raises its Greenwood contribution. Thus all events before all censors gives the highest survival and the smallest Greenwood term, E/[N(N−E)]. All censors before all events gives the lowest survival. Multiplying the exact survival fractions across years bounds the endpoint regardless of unreported within-year order; the interval is then intersected with the printed precision of each risk. Taking the most extreme allowed interaction numerator and a lower bound on its standard error gives the conservative test-statistic bounds in the table. This audit is for sex, where the groups use disjoint people; it does not apply the same independence calculation to tumor locations within the same people.

**Sources:** Kaminski et al., [13-year NordICC trial](https://doi.org/10.1016/S0140-6736(26)00508-8), version of record, Summary, Results, Discussion and Figure 3; [public institutional copy](https://pure.eur.nl/ws/portalfiles/portal/249421918/Long-term_effects_of_colonoscopy_screening_on_colorectal_cancer_incidence_and_mortality.pdf); [publisher supplement](https://ars.els-cdn.com/content/image/1-s2.0-S0140673626005088-mmc1.pdf), Table S2; [published correction](https://doi.org/10.1016/S0140-6736(26)00964-5), concerning figure labels. No participant data or publisher files are redistributed. AI-assisted, not peer-reviewed.
