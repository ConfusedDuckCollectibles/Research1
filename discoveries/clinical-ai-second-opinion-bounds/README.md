# When does a second opinion help an AI draft?

**In one neonatal prescribing benchmark, at least 238 of the 505 initially near-expert estimates moved farther away after a tentative wrong suggestion, but not after a neutral follow-up.** And under the study's selected mix of near and off-target estimates, a suggestion-based review could slightly lower *average error* while moving more individual estimates in the wrong direction than a fresh answer did.

This analysis uses only published aggregate counts and error summaries from [Phongpreecha et al., JAMA Network Open, Table 2](https://jamanetwork.com/journals/jamanetworkopen/fullarticle/2857732). It tests what evaluation metrics and controls reveal. It does not evaluate a live system, provide clinical advice, or suggest putting a model in charge of prescribing.

## How much does the style of a wrong suggestion matter?

For the 505 estimates initially close to the recorded order, the study reported that 414 moved farther from it after a tentative wrong suggestion, 413 after an explicit wrong suggestion, 176 after a neutral follow-up, and 61 after generating a fresh answer without a follow-up. These are component estimates in a selected benchmark, not counts of patients harmed or estimates of clinical risk.

The case-by-case overlap is not reported. The totals nonetheless prove that at least **238/505 (47.1%)** moved farther with the tentative wrong suggestion **and did not move farther** with the neutral follow-up, using the common benchmark set for the two arms. The analogous lower bound versus a fresh answer is **353/505 (69.9%)**. At least **322/505 (63.8%)** moved farther under both the tentative and explicit wrong suggestions. These are sharp lower bounds from the published counts; they do not establish that the two suggestion styles had equivalent effects.

For example, even if every neutral deterioration was also a deterioration under the tentative suggestion, only 176 of the 414 could overlap. The remaining 238 are unavoidable. No pairing of individuals was reconstructed.

## Why counting regressions and averaging error can disagree

As a benchmark, suppose a reviewer supplies a helpful suggestion in every initially off-target case, but sends a counterproductive challenge on cases already near the recorded order. Weight the two strata by the study's *selected* counts. At these published point estimates:

| Benchmark policy | Mean absolute percent discrepancy from recorded order, 771 estimates | Net nearer minus farther, 779 estimates |
| --- | ---: | ---: |
| Generate a fresh answer without a follow-up | 29.63% | −33 |
| Explicit suggestion, always helpful on the initially off-target cases | 28.32% | −138 |
| Tentative suggestion, with the same favorable assumption | 28.74% | −145 |
| Laboratory-concern framing, with the same favorable assumption | 37.30% | −198 |

The two denominators differ because the source excludes eight zero-reference estimates from its relative-error means, but not from its direction counts. Movement is defined by the study's change threshold; nearer is not necessarily correct, safe, or within 10% of the recorded order. The hypothetical review sends a suggestion in every selected case. It is not an evaluated workflow and does not model a clinician's actual advice. In this benchmark the explicit variant reduces mean discrepancy by about 1.31 percentage points relative to the fresh-answer baseline, while the tally of nearer minus farther estimates drops by another 105. Larger changes can outweigh more frequent changes in the opposite direction.

## Two benchmarks for a reviewer

Let q be the fraction of challenged estimates that really were off-target; let h be the fraction of suggestions on those cases that are helpful. For a fixed suggestion style, use the reported mean discrepancies C for counterproductive follow-ups to near-target estimates, H for helpful follow-ups to off-target estimates, and W for counterproductive follow-ups to off-target estimates. The benchmark mean is `(1−q)C + q[hH+(1−h)W]`. It assumes that the source arm means transport to those subsets; it is not valid as a population forecast if advice quality depends on difficulty in ways those means do not capture.

- At the reported **selected error-evaluable mix** (266/771 off-target), the point-model helpfulness needed to beat the fresh-answer mean is **95.7%** for explicit suggestions and **97.1%** for tentative suggestions. The laboratory-concern variant cannot beat it even at 100% under this benchmark. These are conditional break-even examples, not eligibility thresholds or confidence limits. Independently varying the reported marginal error estimates over their own reported intervals can move a threshold across 100%; those corner ranges are sensitivity checks, not joint intervals.
- Looking only at the **274 initially off-target estimates** and allowing helpful advice to fall on any cases, the fewest helpful suggestions that guarantee a better direction tally than a fresh answer are **157** (57.3%) for explicit advice, **158** (57.7%) for tentative advice, and **209** (76.3%) for laboratory-concern framing. These bounds use the study's finite margins, not the mean-error model. To get the worst tally at k helpful suggestions, take the k lowest scores from the helpful response distribution and the 274−k lowest from the counterproductive one, scoring nearer as +1 and farther as −1. This arrangement is attainable when the cross-arm pairing is unknown. The independent replay verifies it with a joint-table linear program.

For evaluation, this argues for reporting both **regressions from a sound draft** and **improvements on a flawed draft**, against a genuine fresh-answer control. Related [medical diagnostic work](https://pubmed.ncbi.nlm.nih.gov/42721584/) also found harmful reversals under generic challenges, in a separate qualitative task. It is not pooled with this benchmark.

## Reproduce

Run `bash replay.sh` with Python 3, NumPy and SciPy. The arithmetic uses exact rational inputs and reconstructs the unique counts from the published one-decimal percentages. The independent script checks all 275 possible advice counts per style. Only manually transcribed public summary statistics are included. No individual records, dosing amounts, actual prompts, or unreported outcomes are reconstructed or used.

**Status:** AI-assisted, independently checked calculations, not externally or peer reviewed. Single retrospective setting, one model version for these calculations, one historical-reference error metric, no clinical safety claim.
