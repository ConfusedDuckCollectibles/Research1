# DYAMOND FAST MRI: what the early stopping result shows

**The first 381 FAST MRI scans crossed DYAMOND's prespecified threshold for taking this population to a larger trial. The count would still reach that threshold if all three non-invasive findings were excluded, but only just: five invasive cancers, exactly the interim target of five.** This was a supplemental diagnostic-yield study in women with an average-density, negative first mammogram. It did not test whether adding or replacing mammography prevents later advanced cancers or deaths.

The [investigators' December 2026 report, RF5-1](https://sabcs.org/events/2026/rapid-fire-5-2/) found eight additional cancers in 381 scans, five invasive and three non-invasive. The [published design](https://doi.org/10.1136/bmjopen-2025-106545) counted all detected cancers, not invasive ones only. The invasive calculation below is a sensitivity check, not a second prespecified endpoint. It is useful because the contribution of in-situ detection and possible overdiagnosis is a distinct question from identifying invasive cancers.

| Counting rule | Cases | Yield per 1,000 scans | Fixed-first-stage exact tail at 4/1,000 |
|---|---:|---:|---:|
| All MRI-detected cancers, as reported | 8 | 21.00 | 0.000180 |
| Invasive cases only | 5 | 13.12 | 0.01949 |
| Invasive-only sensitivity with one fewer case | 4 | 10.50 | 0.06831 |

The one-sided tail is the chance of seeing at least that count in 381 scans under the design's reference yield of 4 per 1,000. It is not a comparison with patients randomized to mammography alone. The report does not establish which of the MRI diagnoses would have become symptomatic or advanced by the next screening round.

## Replay of the trial rule

The protocol designed for **959 evaluable participants** and planned to recruit 1,000 allowing for loss. At stage one (381), 0–1 cases permit stopping for futility, 5+ permit stopping for success, and 2–4 continue. In the replay, continuation succeeds with 8+ total cases at the final look. This models these decision boundaries as binding; it does not assume the trial actually stopped after the report.

If X is binomial with n=381 and Y is independent binomial with n=final evaluable size minus 381, both at the same yield, the chance of declaring success is P(X≥5) plus the sum over x=2,3,4 of P(X=x)P(Y≥8−x). The exact calculation reproduces the design's operating characteristics:

| Final evaluable count, if the trial continues | Chance of success at 4/1,000 | Power at 11/1,000 |
|---|---:|---:|
| 959 (protocol minimum) | 4.798% | 80.314% |
| 960 | 4.814% | 80.376% |
| 971 | 4.989% | 81.040% |
| 972 | 5.005% | 81.099% |
| 1,000 (all recruits hypothetically evaluable) | 5.477% | 82.654% |

If the final count threshold were held fixed, 972 evaluable scans would be the first sample size that takes the null probability above 5%. The distinction between enrolled and evaluable matters to this replay, **not** to whether the observed interim count crossed its boundary. There is no evidence the trial used the hypothetical 1,000-evaluable rule. As a separate reporting-selection diagnostic, conditioning on interim success (X≥5) gives P(X≥8 | X≥5)=0.00922 at the reference and a conditional one-sided 95% lower yield of 7.25 per 1,000 under the same binomial model. That is not the investigators' published confidence interval or an adjustment for unknown study conduct.

## What the 381 scans also generated

- 44 recalls (11.5%) and 37 biopsy workups (9.7%). At least 29 women underwent biopsy without a reported cancer diagnosis at this cut, because at most eight of the 37 could be among the eight detected cancers.
- 30 different women were invited back for another MRI at year one. Recall or invitation for repeat MRI affected 74/381 (19.4%).
- Of 256 survey respondents, 207 preferred screening that included MRI or used MRI alone. Among the 381 scanned participants, the corresponding sample fraction is bounded by 54.3%–87.1% under arbitrary nonresponse. This does not estimate preference among women who declined the scan or in the national screening population.

The strongest decision these data support is whether to **include** this group in a definitive screening trial. That trial would need to measure interval or advanced cancers, downstream investigations and treatment, and costs and harms. The interim count is not a complete screening policy comparison.

## Reproduction

Run `python replay.py` with SciPy. Direct sums of binomial terms and SciPy's binomial routines independently reproduce the boundary probabilities. Inputs come from the [study design](https://europepmc.org/articles/PMC12481369) and the [public investigator abstract](https://sabcs.org/events/2026/rapid-fire-5-2/). [Trial registration ISRCTN74193022](https://www.isrctn.com/ISRCTN74193022).

AI-assisted research note, not externally peer reviewed or clinical advice.
