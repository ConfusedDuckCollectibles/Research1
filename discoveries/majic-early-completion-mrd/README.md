# MAJIC: early treatment completion and a year-two leukemia blood test

**The similar headline response rates do not imply that similar numbers of people finished treatment early and tested below the same leukemia threshold at year two.** Under the denominators reconstructed from the public results, at least 104 of 301 people assigned venetoclax plus obinutuzumab (VO) met both conditions at the stricter threshold, versus at most 67 of 306 assigned acalabrutinib plus venetoclax (AV). That is a minimum gap of 12.66 percentage points in the trial records, not a survival estimate or a confidence interval.

## The comparison

The randomized MAJIC trial compared two first-line regimens in chronic lymphocytic leukemia or small lymphocytic lymphoma. Its early analysis reports best overall responses of 90.7% with VO and 91.2% with AV. The protocol allowed patients to finish treatment after approximately a year of venetoclax if they met clinical response and blood-test criteria. We asked a different question: what do the public counts prove about meeting those stopping criteria and also having a documented negative blood test at the year-two visit?

| Assigned regimen | Randomized | Treated | Finished early per criteria | Year-two blood MRD below 1 in 100,000 | Below 1 in 10,000 | Reported grade ≥3 infection |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| AV | 306 | 305 | 67 | 117 | 158 | 25 |
| VO | 301 | 296 | 242 | 163 | 208 | 31 |

Counts are reconstructed, not patient-level data. The [investigators' abstract](https://onlineprogram.hematology.org/paper-details.aspx?pid=683767) gives the randomized and treated counts, early completion percentages (22.0% and 81.8%), MRD percentages, and safety percentages. The [ASH press summary](https://www.hematology.org/News-and-Media/Press-Releases/2026/AV-and-VO-Combinations-Yield-Similar-Responses-for-CLL-and-SLL) explicitly describes the strictly negative year-two percentages among all participants. Both year-two thresholds are reconstructed with randomized denominators. The early completion percentages do not round from any count on the corresponding randomized denominator; using treated denominators gives 67/305 and 242/296 uniquely. The abstract does not explicitly label the completion denominator; readers should verify it against the full trial report when available. Severe infection counts use the explicit treated population.

## What the overlap can and cannot be

Let N be the randomized count, S the qualifying early stops, and M the year-two MRD-negative count. Even if every possible year-two negative is assigned to people who did not stop early, at least max(0, S + M − N) must come from people who did. At most min(S, M) can overlap. If excluding patients with a reported grade ≥3 infection, subtract the number with such an infection from the lower bound (not below zero). There is no patient-level linkage in the public analysis.

| Criteria | AV possible count | VO possible count | Minimum gap, VO minus AV |
| --- | ---: | ---: | ---: |
| Early stop + strict negative | 0–67 | 104–163 | 12.66 pp |
| Early stop + strict negative + no reported severe infection | 0–67 | 73–163 | 2.36 pp |
| Early stop + negative below 1 in 10,000 | 0–67 | 149–208 | 27.61 pp |
| Early stop + negative below 1 in 10,000 + no reported severe infection | 0–67 | 118–208 | 17.31 pp |

Taking 67 as the maximum possible AV stop count, the strict blood-test comparison would remain positive even if the true VO early-stopping count were as low as 204. The ancillary strict comparison excluding severe infections needs at least 235. Conversely, at least 79 of the reconstructed 242 early VO completers did **not** have a documented strictly negative result at year two; the aggregate data cannot distinguish missing tests from positive tests for them.

These are bounds on the observed trial records, not extrapolations to missing MRD values. Absence of a reported severe infection is not proof of absence during a common two-year window. The abstract does not publish the timing of infection for this overlap, sustained negativity between visits, subsequent therapy, or the treatment effect of stopping early. Time of the stopping assessment differed by arm. The [registered primary comparison](https://clinicaltrials.gov/study/NCT05057494) is progression-free survival noninferiority; the data shown here cannot establish it. No individualized treatment conclusion follows.

## Reproduce

Run `python3 verify.py`. It reconstructs rounded counts with integer inequalities, computes the bounds, and independently enumerates feasible overlaps including the treated-only subset. Only public aggregate inputs were used. AI-assisted independent reanalysis of interim conference data, not externally peer reviewed.
