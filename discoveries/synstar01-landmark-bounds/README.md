# How much early progression-free benefit survives worst-case censoring in SYNSTAR01?

**Result.** In this 399-person randomized lung cancer trial, the five-month progression-free difference favored SYS6010 by **at least 10.8 percentage points** under either assessment, even if every unresolved outcome was assigned against SYS6010. The corresponding sign is not assumption-free at six months. The published severe-toxicity excess survives a separate denominator check. These findings do not establish longer overall survival, improved quality of life, or how often the same person had both benefit and harm.

## What was checked

The [trial report](https://doi.org/10.1016/S0140-6736(26)02337-8) gives a primary progression-free survival hazard ratio of 0.36 (95% CI 0.27–0.48). In an alternative supplied with the trial report that counted a new anticancer therapy as a progression-free survival event, the hazard ratio was 0.42 (0.32–0.55; appendix Table S2). This audit asks a different question: how much of the absolute difference at a fixed landmark can be established by the displayed risk tallies, without assuming the unobserved outcomes had the same prognosis as the observed ones?

At an instant immediately before each plotted month, if `N` were randomized, `R` were still at risk and `C` were cumulatively censored, the completed fraction known or potentially still progression-free lies between `R/N` and `(R+C)/N`. The lower extreme treats earlier censors as events before the landmark; the upper treats them as progression-free at that landmark. Using the instant just before the month avoids assuming what happens at a tie. If the published cumulative censor count includes censors at the landmark still counted in the risk set, the upper bound is conservative. The analysis takes recorded event times and last-known progression-free dates as given; it does not correct misclassification, interval-censored biological progression, or differences in scan timing.

Subtracting the opposite endpoints gives these percentage-point bounds for SYS6010 minus chemotherapy:

| Months since randomization | Independent review | Investigator assessment |
|---:|---:|---:|
| 2 | +2.44 to +12.45 | +1.94 to +11.45 |
| 3 | +3.91 to +16.93 | +1.40 to +12.92 |
| 4 | +6.40 to +20.43 | +3.90 to +15.92 |
| 5 | **+10.87 to +27.91** | **+10.87 to +24.90** |
| 6 | −0.25 to +49.89 | −6.76 to +41.37 |
| 9 | −18.90 to +58.84 | −18.39 to +56.84 |
| 12 | −23.95 to +64.33 | −27.45 to +60.31 |

Five months was selected from the figure for description, not as a confirmatory trial endpoint. The two assessments use the same participants, not independent samples. At six months, the independent-review bound crosses zero only under at most one aggregate completion, the one assigning **none** of the 59 censored SYS6010 participants and **all** of the 41 censored chemotherapy participants as progression-free. This is a tipping assignment, not a probability. The investigator assessment is more sensitive to missing outcomes at six months. These are bounds on completed sample margins, not confidence intervals and not a reanalysis of the trial's hazard ratios.

## Benefit and harm answer different questions

The reported grade ≥3 treatment-related adverse event counts are 129/197 for SYS6010 and 66/192 for chemotherapy (appendix Table S6). Moving to the randomized denominators and treating all 2 and 8 noninitiators as arbitrarily unresolved gives a **+27.82 to +32.83 percentage-point** difference. This sensitivity calculation checks the denominators only. It does not standardize exposure or follow-up and cannot turn the observed safety totals into a five-month adverse-event endpoint.

The appendix's global-health deterioration endpoint did not demonstrate improvement (hazard ratio 1.25, 95% CI 0.97–1.62; Figure S5A). A lower progression rate and a higher severe adverse event rate are compatible. The public figures and tables do not report the patient-level overlap and cannot establish a composite net benefit.

## Reproduction

- [Primary Figure 2A](https://ars.els-cdn.com/content/image/1-s2.0-S0140673626023378-gr2_lrg.jpg), SHA-256 `5d65276f426cd624413e205bcc206ad7c10ee3078b678f3a444b474bd8a4785c`: independent-review risk and cumulative censor counts.
- [Supplementary appendix](https://ars.els-cdn.com/content/image/1-s2.0-S0140673626023378-mmc1.pdf), SHA-256 `85376dd7e2a788146d8d360f31793fde18274365176420533a2728b6ed4ee003`: investigator Figure S1, quality-of-life Figure S5A and Tables S1, S2 and S6. Counts were read visually and cross-checked via OCR.
- Run `python3 bounds.py` to reproduce [the output](replay.txt) from the transcribed [aggregate risk counts](risk.csv). Two calculations, direct rational endpoints and exhaustive integer assignments, agree. Terminal event counts reconcile with both plotted totals.

This is an AI-assisted audit of public aggregate results. It has not been externally peer reviewed and is not treatment advice.
