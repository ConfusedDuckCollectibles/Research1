# NAPOLI 3: time without recorded worsening is not time alive in good health

In the NAPOLI 3 trial of first-line therapy for metastatic pancreatic cancer, the published 18-month performance-status curves show about **59% vs 46%** without recorded worsening. But even if every patient whose survival follow-up had ended were still alive, **at most 33.7% vs 27.1%** of the randomized groups could have been alive then. The curves cannot represent the fraction alive and free from worsening. This audit does not change the trial's overall survival benefit or establish that either treatment worsens quality of life.

## Separate the two questions

- **Clinician-rated functioning.** The [exploratory report, Figure 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC12345255/figure/fig4/) estimates time to the first recorded ECOG performance status of 2 or higher. If there was no such record, follow-up stops for this analysis at the last assessment. Death itself is not an event in this curve. The authors describe missing assessments and the limits of the exploratory analysis.
- **Alive without worsening.** A patient must meet both conditions. This probability can never exceed the fraction alive. The [primary paper, Figure 2A](https://doi.org/10.1016/S0140-6736(23)01366-1) and the exploratory paper use the same July 23, 2022 cutoff and start follow-up at randomization.

### A same-clock count check

The bracketed figures in the primary survival figure are cumulative censors. Subtracting them and the still-at-risk counts from the randomized totals gives the known deaths by the landmark. Treating everyone with unknown survival status as alive then gives a conservative ceiling.

| 18 months after randomization | NALIRIFOX | Nab-paclitaxel + gemcitabine |
|---|---:|---:|
| Randomized | 383 | 387 |
| Still at risk for death | 32 | 28 |
| Cumulative survival censors | 97 | 77 |
| Recorded deaths by the landmark | 254 | 282 |
| Maximum possible fraction alive | 33.7% | 27.1% |
| Figure 4, no recorded ECOG worsening (approx.) | 59% | 46% |

Figure 4 still had nine and one patients at risk for first recorded ECOG worsening at 18 months. Using these as minimum verified follow-up counts and the alive ceilings as maxima yields a **conservative −24.8 to +33.4 percentage-point bracket** for the difference in the fraction alive without a recorded first worsening. This uses only aggregate margins; it is not a confidence interval, a sharp bound given all possible trial data, or the difference in patients' actual ability to function. Both directions remain possible within the bracket.

### The questionnaire analysis has the same interpretation trap

The [original statistical plan, §3.4.3.1, p. 34](https://cdn.clinicaltrials.gov/large-docs/35/NCT04083235/SAP_001.pdf) describes landmark rates of being “alive without deterioration” immediately after specifying that deaths and progression are not counted as deterioration events and follow-up is censored at the last available assessment. The published questionnaire analysis [Figure 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC12345255/figure/fig2/) includes only patients who completed a baseline and at least one later questionnaire (245 of 383 and 232 of 387), so its percentages cannot simply be compared with overall survival percentages as if the denominators were the same. Even after multiplying its approximate 18-month estimates by those subgroup fractions, the point estimates imply about 30.5% and 24.3% of all randomized people were alive without questionnaire deterioration if interpreted literally; the whole-trial survival curves estimate 26.2% and 19.3% alive. This second comparison concerns separate model-based estimates, not a violation of the raw count bound in the smaller questionnaire subgroup.

## Replay and limits

Run `python3 verify.py` for the exact integer count bounds and the conservative questionnaire calculation. The figure values can be checked in the [publisher's performance-status chart](https://ars.els-cdn.com/content/image/1-s2.0-S2059702925014036-gr4.jpg), [primary survival chart](https://ars.els-cdn.com/content/image/1-s2.0-S0140673623013661-gr2.jpg) and [questionnaire chart](https://ars.els-cdn.com/content/image/1-s2.0-S2059702925014036-gr2.jpg). No images or patient-level data are redistributed.

To resolve the comparison, report survival and worsening on a common randomized clock, count death as a failure for the joint endpoint, and show how conclusions change under different assumptions for unobserved functioning. This independent aggregate audit was prepared with AI assistance and has not undergone external peer review.
