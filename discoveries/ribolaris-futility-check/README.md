# What the RIBOLARIS interim checks establish

**Independent reanalysis of published aggregate data and the trial's statistical plan. Not peer reviewed.** The trial showed that a genomic rule could be used to assign some participants to postoperative treatment without chemotherapy. Its December 2026 report does not establish that chemotherapy omission preserves outcomes. Under the trial plan's own count model at the nominal follow-up times, a cohort at the trial's unacceptable benchmark would still pass both interim futility checks about **76%** of the time.

## Reconstructing the two checkpoints

The [phase 2 report](https://doi.org/10.1038/s41591-026-04804-w) reports the continuation decisions, not the primary distant metastasis-free survival (DMFS) result. The statistical analysis plan in the [public supplement](https://static-content.springer.com/esm/art%3A10.1038%2Fs41591-026-04804-w/MediaObjects/41591_2026_4804_MOESM1_ESM.pdf), sections 4.5–4.7, gives example stopping rules at exactly 300 and 800 patient-years: stop at nine or more events at the first look, or 20 or more cumulatively at the second. Let the event count over the first 300 patient-years and the additional count over the next 500 be independent Poisson increments with a constant rate. Summing the probabilities with first count at most 8 and total count at most 19 gives:

| Assumed five-year DMFS in this model | Probability of passing both checks |
|---|---:|
| 85% | 8.1% |
| 90% | 67.6% |
| 90.6% (the trial benchmark) | 75.8% |
| 92% | 90.1% |
| 96% | 99.9% |

The code reproduces this by two routes: summing independent increments and conditioning on the total event count. At exactly 1,300 patient-years the same calculation reproduces the plan's primary boundary of at most 17 events. Actual patient-years may differ from the nominal examples, changing thresholds. These are probabilities under prespecified model scenarios, not estimates of patient outcomes, a probability the treatment works, or a replacement for the trial analysis. The planned primary analysis uses an event-rate criterion in the selected postsurgical low-risk cohort; the plan separately specifies a later five-year analysis.

## Enrollment and treatment burden

The article reports **547 of 1,055 (51.8%)** evaluable participants met the rule and omitted chemotherapy; that is **547 of 1,100 (49.7%)** documented protocol omissions among all enrollees. The latter treats the 45 without an assignment as not having a documented protocol omission, not as known to have received chemotherapy. It does not estimate how many would have received chemotherapy in usual care.

Table 2 reports **634** participants with at least one grade 3 or higher adverse event during preoperative therapy. From these totals alone, at least **81** of the 547 documented omitters must also have experienced such an event (547 + 634 − 1,100). At most **466 of 1,100 (42.4%)** can have both the documented omission and no reported grade 3 or higher preoperative event. Those are sharp aggregate bounds without a published patient-level overlap for the pair, not measured overlap rates or toxicity comparisons with chemotherapy. An adverse event need not have been caused by the study treatment.

The interim results support feasibility, not a comparative safety claim. This single-arm design cannot establish that the full strategy is as effective or less toxic than standard care. No treatment recommendations are made.

Run `python3 verify.py` to reproduce. It uses only the Python standard library and public aggregate numbers. Prepared with OpenAI assistance; no author confirmation.
