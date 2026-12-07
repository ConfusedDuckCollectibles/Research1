# BASIS at three years: which conclusions survive missing follow-up?

In BASIS, a Chinese randomized trial of recently symptomatic, severe intracranial artery narrowing, 501 participants were assigned to balloon angioplasty plus aggressive medical management or to medical management alone. The December 2026 three-year report found fewer outcomes in the angioplasty group. This check asks what the published totals alone can establish if every missing follow-up could go either way. It uses only public aggregate numbers.

## Results

| Binary endpoint | Published counts, balloon vs medical management | Observed crude difference | Extreme completion range |
| --- | ---: | ---: | ---: |
| Three-year qualifying-territory stroke or any death | 11/249 vs 31/252 | −7.88 pp | −12.25 to −1.86 pp |
| Three-year stroke, myocardial infarction or vascular death | 13/249 vs 32/252 | −7.48 pp | −11.84 to −1.45 pp |
| Day 360 to year three, stroke or any death among the landmark cohort | 3/241 vs 8/229 | −2.25 pp | −7.05 to +3.98 pp |

**The direction of the three-year count differences survives this missingness check; their statistical significance need not.** The landmark point estimate can reverse with just six additional balloon-group events and no additional medical-group events. The paper's 2024 report found 8/249 versus 23/252 events by year one on the matching territorial stroke or death definition; the three-year report adds only 3 versus 8. The three-year separation is not evidence by itself that there is additional benefit *after* year one, and the landmark analysis cannot establish that the effect stopped either. Conditioning on being event-free and observed at a landmark can break the comparability created by baseline randomization.

### What the bounds mean

Each arm's reported incomplete three-year visits (15 versus 11) is an upper cap on the unknown binary outcomes in the sensitivity analysis. This allows a new event for every one of those participants even if some had already contributed an event or had known event status. For the landmark row we conservatively allow the same caps: the public counts do not tell us how many of the incompleters were in the event-free landmark cohorts and still at risk for the outcome. The bounds are conditional on these caps; they do not address misclassification or unreported endpoint missingness among follow-up completers.

For each row the script enumerates all 192 completions. The endpoints of the range follow by monotonicity of `(observed_balloon + a)/n_balloon − (observed_medical + b)/n_medical`. Two-sided Fisher benchmarks use the completed binary counts, not the trial's Cox/log-rank analysis. In a treatment-only missing-event scenario, seven additional balloon events are sufficient to move the crude territory-stroke/death Fisher result above 0.05; five suffice for the broader event composite. These are illustrations of statistical sensitivity, not replacement tests or confidence intervals. No competing-risk model, event-time reconstruction, multiplicity correction, or clinical recommendation is implied.

### Disability: a conditional distribution-free check

The report gives a three-year modified Rankin scale generalized odds ratio of 1.38 using a Wilcoxon–Mann–Whitney approach. **If** this is the unadjusted split-tie odds and the 15/11 visit counts bound the number of missing disability ranks, the favorable *direction* also survives arbitrary outcomes for missing patients. This is a conditional calculation: the exact score-analysis denominators, handling of deaths/missingness, and split-tie implementation were not reproduced from participant data.

For a balloon–medical pair, give the balloon arm one point for a better score and half for a tie. The observed fraction scored is `odds/(1+odds)`, at least 0.578947 at the lower edge of rounding 1.38. At least `234×241/(249×252) = 0.89874` of all pairs are observed under these assumptions. Even crediting zero for every pair involving an unobserved outcome gives a full-cohort fraction above 0.5203, versus 0.5 for equality. The minimum observed pair fraction required for this argument is just over 0.86364. These are bounds on a rank point estimate, not a confidence statement or evidence for any specific disability threshold.

## Reproduce

Run `python3 replay.py` with standard-library Python. It uses rational arithmetic and exact integer hypergeometric probabilities. It cross-checks the signs by integer cross-multiplication and the binary corner tables were independently checked with SciPy.

## Sources
Related Research1 note: [one-year rescue-procedure timing](../basis-rescue-stroke-timing/), a separate analysis of the original one-year combined outcome.


- [Three-year BASIS report, figure and table](https://doi.org/10.1001/jama.2026.23893).
- [One-year BASIS report, Table 2](https://doi.org/10.1001/jama.2024.12829).
- [Author preprint with 234/241 three-year follow-up completers](https://doi.org/10.2139/ssrn.7085284). Counts that differ from the final paper are not used.
- [Method paper explaining half-credit when disability ranks tie](https://pubmed.ncbi.nlm.nih.gov/25196780/).

Independent public-summary sensitivity analysis; not peer reviewed.
