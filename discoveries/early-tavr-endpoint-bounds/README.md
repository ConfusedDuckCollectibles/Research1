# What makes up the EARLY TAVR trial's headline difference?

**In the original 901-patient trial report, the share of people with the broad primary outcome differed by 18.48 percentage points. The difference for death or any stroke alone was between 1.81 and 4.03 points.** The latter combined count was not reported by arm for that data cut in the papers we used. It can be bounded by combining two sets of published aggregate counts, without access to individual records.

The bounds concern recorded events over available follow-up, not the effect on a future patient's risk. They do not say that the remaining difference was unimportant or merely a bookkeeping artifact.

**[Dec. 3 follow-up: removing events counted only because of procedure timing](removal-audit.md).** Exact bounds using the FDA’s separate acute-admission row leave a 0.77–12.42-point gap in recorded events, rather than 18.48 points. This is not a fixed-time risk estimate.

## Three ways to count outcomes

All differences below are surveillance minus early valve replacement, as a fraction of those randomized (446 and 455, respectively).

| People with at least one of these outcomes | Early TAVR | Surveillance | Difference |
|---|---:|---:|---:|
| Death, any stroke, or broad unplanned cardiovascular hospitalization | 122 | 202 | 18.48 pp |
| Death, any stroke, or adjudicated heart failure hospitalization | 62 | 95 | 7.67 pp |
| Death or any stroke | 50–55 | 62–67 | **1.81–4.03 pp** |
| Broad primary outcome recorded, but neither death nor stroke recorded | 67–72 | 135–140 | **14.44–16.66 pp** |

Ranges are jointly constrained; the last two rows are the disjoint partition of the first row. The fourth row accounts for **78–90% of the observed crude difference** in the first row. It can include clinically important hospitalizations as well as procedures counted under the protocol. This fraction is not a causal attribution to any particular kind of hospitalization. The stricter heart-failure composite still differs by 7.67 points, so it is also wrong to assume that all of the headline difference disappears when the broader hospitalization definition is replaced.

## How to recover the bounds

- [Original randomized trial, Table 2](https://doi.org/10.1056/NEJMoa2405880): 38 versus 41 deaths, and 19 versus 30 people with stroke. Adding the two numbers in an arm can count a person twice.
- The same table gives 8 versus 13 people with disabling stroke and 44 versus 50 with death or disabling stroke. Inclusion-exclusion therefore proves at least 2 and 4 people, respectively, were in **both** the death and any-stroke categories.
- [2026 guideline-indications analysis, Table 3](https://doi.org/10.1016/j.jcin.2026.08.016): its two baseline strata contain 49 people with stroke, 119 with death or heart failure hospitalization, and 157 with at least one of those three outcomes. So just 49 + 119 − 157 = 11 people can be in both the stroke category and the death-or-heart-failure category. Every overlap of stroke with death is included in those 11.
- Only five additional death–stroke overlaps remain to allocate across both randomized groups. Put all five in surveillance to reach the 1.81-point bound; put all five in early TAVR to reach the 4.03-point bound. The calculation also checks the stratum-level margins and the arm-level heart failure margins reported in the [FDA's decision summary, Table 10](https://www.accessdata.fda.gov/cdrh_docs/pdf14/P140031S182B.pdf). Both bounds are attainable given the checked counts.

No survival times, censoring histories, or patient records were needed. The 2026 analysis has the same 901 patients, the same 324 primary events, and matching death, stroke, disabling stroke, and heart failure totals. We take the randomized denominators from the original report and FDA table; the 2026 abstract's 445 for the early arm is inconsistent with the stated 901 total.

## Interpretation

The original trial allows an early valve procedure in the surveillance arm, or an early repeat intervention in the TAVR arm, to qualify under its broad hospitalization definition. Our bounds do not tell which individuals were counted solely because of such a procedure. They also do not establish a statistically significant death-or-stroke effect or a five-year risk difference. The 901 participants did not all have equal follow-up. For a separate, fixed-horizon example, the FDA's Table 6 gives two-year Kaplan–Meier estimates for death or stroke of 5.9% versus 5.7%. The original paper's prespecified death-or-disabling-stroke comparison also did not establish a difference (HR 0.87, 95% CI 0.58–1.31). These distinct estimands should not be pooled.

## Reproduce

Run `node bounds.cjs`; compare with [results.json](results.json). The script checks the algebraic endpoints using an independent integer feasibility search over the overlap counts. It operates only on aggregate margins that the cited reports publish. Its witness allocations are synthetic, not reconstructed individuals. No third-party data files or code are redistributed. This AI-assisted methods note has not been peer reviewed or confirmed by the trial authors and is not treatment guidance.
