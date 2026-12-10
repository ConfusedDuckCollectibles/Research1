# What two IgA nephropathy trials show about kidney replacement

**The lab result and the dialysis question have different answers.** In VISIONARY, all 29 participants with a composite kidney event also met its sustained 40% filtration-loss criterion. There were only five reported kidney-replacement starts, all on placebo. A separate randomized trial, TELIGAN, adds at least two confirmed placebo cases of maintenance dialysis and none on treatment. Across the two trials, the public reports therefore establish a lower bound of **0 of 418 treated versus at least 7 of 410 placebo participants with recorded kidney replacement**, over roughly two years. This is a signal across trials, not proof that either drug alone prevents dialysis.

## Reconstructing the counts without double-counting

| Trial | Treatment | Placebo | What actually counted |
| --- | ---: | ---: | --- |
| VISIONARY | 0/259 | 5/251 | Initiated kidney replacement therapy; individual dialysis and transplant counts were not established from the sources used |
| TELIGAN | 0/159 | at least 2/159 | The sponsor explicitly identified two maintenance dialysis cases among five placebo kidney-failure composite cases; unknown transplants are not assumed |
| ORIGIN 3, separate sensitivity | 0/214 | 7/214 | Long-term dialysis, transplant **or death**; not a kidney-replacement-only count |

In VISIONARY, the indicator for the broad composite and the indicator for a sustained 40% filtration drop had identical patients in each arm: the latter is a subset by definition and had exactly the same count, 1 versus 28. That does **not** mean that times to first event were identical; another component could have happened earlier. The reported hazard ratio of 0.029 is for the broad composite. At most five placebo participants could have had replacement therapy as their first event, and no treated participant had it. The narrower union of sustained eGFR below 15 or replacement therapy is 1 versus 10–15, depending on unknown overlaps; that union is still not dialysis or transplant alone. The independently reported benefit on kidney filtration remains intact.

## Exact count check and sensitivity

Conditional on the observed case count within each trial, under no treatment association the number of treated cases follows a hypergeometric distribution. Multiply trial-specific distributions by convolution, without pooling patients as though they came from one trial. With all reported cases on placebo, the lower-tail calculation independently reduces to multiplying the probabilities of drawing only placebo participants within each trial.

- VISIONARY alone (five cases): equal-tail exact two-sided p = 0.0566 and conditional OR 95% interval 0–1.05. The probability-ordered two-sided Fisher calculation is 0.0283 because the opposite extreme is slightly more probable in the larger treatment arm. With sparse events, this result depends on the two-sided convention; neither calculation is a prespecified replacement-therapy end-point test.
- Using only the seven directly confirmed control cases in the two trials above: equal-tail exact two-sided p = 0.0141; under a working common-OR model the conditional upper 95% bound is 0.673. Additional control-only TELIGAN transplant cases, if any, would strengthen the count test. If one additional treated case is hypothetically added to VISIONARY, the equal-tail p becomes 0.0641. This is a sensitivity calculation, not evidence of missed cases.
- Adding ORIGIN 3 as a **separate** sensitivity, if its one reported placebo death covers the same follow-up as the efficacy endpoint, at least six of seven severe cases in that arm involved dialysis or transplant. Under that assumption the exact equal-tail p becomes 0.000213 using the lower counts across all three. If all three randomized but not analyzed ORIGIN 3 patients were treated and had a qualifying event, the same test gives 0.0186. This addresses only those three exclusions in a deliberately severe scenario, not missing follow-up or informative censoring. The two-trial result above does not depend on ORIGIN 3 or the death assumption.

These are exploratory analyses of aggregate counts, not the trial time-to-event models. Differences in replacement definitions, follow-up, treatment discontinuation, rescue, and endpoint adjudication limit interpretation. There was no head-to-head comparison, systematic search of every therapy, adjustment for selective reporting or multiplicity, or patient-level assessment of censoring. These findings do not establish a class effect, a lifetime benefit, or dialysis-only prevention, and are not medical advice.

## Reproduce

Run `node audit.mjs` from this directory. It uses only published aggregate numbers transcribed in `inputs.json`, no patient data. It verifies the zero-treated-cases calculations by a second formula and checks all allowable overlap counts. Machine-readable results are in `results.json`.

Primary sources: [VISIONARY article](https://doi.org/10.1056/NEJMoa2609127), [investigators’ component table](https://www.asn-online.org/education/kidneyweek/2026/program-abstract.aspx?controlId=4601954), [TELIGAN investigators’ report](https://www.asn-online.org/education/kidneyweek/2026/program-abstract.aspx?controlId=4590027), [TELIGAN sponsor's dialysis count](https://ir.vorbio.com/news-releases/news-release-details/telitacicept-demonstrates-durable-preservation-kidney-function), [TELIGAN protocol endpoint](https://clinicaltrials.gov/study/NCT05799287), and [ORIGIN 3 article](https://doi.org/10.1056/NEJMoa2610103) (Figure 1D and safety Table 3; [public copy](https://dunwoodyconsult.com/wp-content/uploads/2026/11/Barratt-ORIGIN3-NEJM-2026.pdf)). The broader [November eGFR synthesis](https://doi.org/10.64898/2026.10.29.26366792) separates filtration measures from mature kidney-failure evidence; this smaller audit checks the lower bound on recorded replacement events, not drug rankings.

AI-assisted research note; not externally peer reviewed. Checked 2026-12-10.
