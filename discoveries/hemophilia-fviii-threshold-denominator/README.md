# What the 40% factor VIII cutoff missed in ASH abstract 601

The factor VIII cutoff missed **120 of 161 participants with high bleeding scores (74.5%)** in the genotype-positive subgroup, not 22.7% of high scorers. The **22.7%** figure answers the reverse question: of 529 participants with factor VIII at or above the cutoff, 120 had high bleeding scores. Both numbers describe the same 120 participants.

We reconstructed the subgroup's aggregate table from the counts and rounded percentages in [ASH oral abstract 601](https://onlineprogram.hematology.org/paper-details.aspx?pid=689409) (Chao et al., 2026). The [ASH press release](https://www.hematology.org/News-and-Media/Press-Releases/2026/Main-Test-for-Hemophilia-A-Found-Unreliable-in-Women) describes 22.7% using the language of missed cases without distinguishing the two denominators. The abstract itself reports 25.5% sensitivity, consistent with a 74.5% miss fraction. This check clarifies the reporting; it does not contradict the investigators' scientific conclusion.

| Factor VIII activity | High bleeding score | Other score | Total |
| --- | ---: | ---: | ---: |
| Below 40% | 41 | 75 | 116 |
| At least 40% | 120 | 409 | 529 |
| Total | 161 | 484 | 645 |

The endpoint is a high age-adjusted ISTH bleeding assessment score in the study, not a diagnosis of hemophilia or a prediction of a future bleeding episode. The low-cutoff rule identifies 41/161 high scorers (25.5%). The high-score fraction is 41/116 (35.3%) below the cutoff and 120/529 (22.7%) at or above it. The pooled 808-person cohort has a different denominator and its exact threshold sensitivity is not given.

### What the pooled margins do identify

The 163 genotype-negative participants include 9 below 40% and 28 with high scores, uniquely implied by the printed 5.5% and 17.2% at the stated sample size. Between 0 and 9 of the 28 can be below the cutoff. Pooling both genotype groups therefore gives **41–50 detected among 189 high scorers** (21.7–26.5% sensitivity), or **139–148 missed** (73.5–78.3%). Both endpoints are attainable using the reported margins alone. This is a bound over feasible tables, not a confidence interval. It does not assume the genotype-negative participants were healthy controls; the abstract and release explicitly warn that this was not a representative comparison group.

### Replay and scope

Run `python3 replay.py` in this directory. The standard-library replay uses exact integer rounding intervals and checks the pooled range by both direct margin arithmetic and exhaustive cell enumeration. No individual records were accessed or reconstructed. An earlier [controlled cross-sectional study](https://pmc.ncbi.nlm.nih.gov/articles/PMC4490107/) also found higher bleeding scores among carriers despite factor VIII levels in the normal range; that qualitative point is not new here. This AI-assisted check has not been externally reviewed and makes no recommendation about diagnostic thresholds, testing, or treatment.
