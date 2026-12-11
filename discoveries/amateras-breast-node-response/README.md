# What the AMATERAS-BC surgery-omission rule missed

**At least 41 patients who did not qualify to skip surgery had no invasive cancer in either the breast or the assessed lymph nodes at surgery**, even under the least favorable way of matching the trial's published pathology counts. These missed responders represent **at least 17.3%** of all patients who could have had that pathological response in the earlier analyzed cohort, even if every clinically selected patient truly had no invasive cancer. This does not mean those 41 patients could safely have skipped surgery. It shows that clinical eligibility and pathological response are not interchangeable.

The [later AMATERAS-BC result](https://doi.org/10.1200/JCO-26-02543) is also encouraging on its own terms: three-year distant-metastasis-free survival was 98.5% among 195 selected patients managed without immediate breast or axillary surgery, with continued treatment, surveillance, and rescue surgery when indicated. The trial exceeded its prespecified 93% threshold. It did not randomize eligible responders to immediate surgery versus the omission strategy.

## What pathology establishes

This calculation uses **Table 3 of the separate earlier analysis** of the same trial ([Shigematsu et al., 2026](https://doi.org/10.1007/s10147-026-02967-7)). It included 340 people who started systemic treatment, 196 of whom met the clinical complete-response rule. Of the 144 not selected by the rule, 136 were formally classified as non-cCR in the surgical analysis and 126 had surgical pathology. We keep the 18 outside that pathology table as unverified rather than treating them as residual disease. The results do not mix the earlier 196 selected patients with the later analysis's 195.

Among the 126 surgical specimens:

- **53** had no invasive tumor in the breast: 28 had no breast tumor at all (`ypT0`), and 25 had residual in-situ disease but no invasive tumor (`ypTis`).
- **116** had a `ypN0` label. For a conservative lower bound, subtract both cases reported as having no axillary staging, leaving at least **114** with confirmed negative nodes.
- With no patient-level cross-tabulation, at least `53 + 114 − 126 = 41` patients must be in both categories. No more than 53 of these 126 can meet both criteria. Requiring no in-situ disease either gives a conservative range of **16–28** instead.

For the fraction of true invasive-tumor-free responders the clinical rule missed, assign **all 196** selected patients a true complete response and **none** of the other 18 unverified nonselected patients one. This is the best possible completion for the rule, yet it misses at least `41/(196+41) = 17.3%`. The unverified cases could make that fraction larger. This is a bound for the observed cohort, not a population sensitivity confidence interval. The study does not identify how many selected patients still had residual disease before radiation: those patients were not scheduled for surgical pathology. A favorable result after radiation and continued therapy does not establish that no tumor was present beforehand.

## How many entered and stayed on the no-immediate-surgery pathway?

The later analysis reported **195/327 = 59.6%** among patients assessed for clinical response, or **195/342 = 57.0%** among all eligible patients. These denominators answer different questions. The [conference report](https://www.aacr.org/about-the-aacr/newsroom/news-releases/some-women-with-early-stage-her2-positive-breast-cancer-with-no-detectable-disease-after-treatment-may-skip-surgery/) records at least four later operations after recurrence. Therefore at most **191/342 = 55.8%** of all eligible patients both entered the omission pathway and had no documented later surgery during the reported follow-up. That is an upper bound on those two conditions together, not a three-year Kaplan–Meier estimate or a promise that later surgery was unnecessary. The published survival outcome credits outcomes under a pathway that includes rescue.

For scale, if the true omission-protocol distant-metastasis-free survival were exactly the reported 98.5%, no comparator could beat it by more than **1.5 percentage points**, since survival cannot exceed 100%. Using the study's lower confidence limit (95.3%) instead gives a ceiling of about **4.7 points** for a hypothetical surgical advantage **in the same population, over the same horizon and with the same outcome definition**, under the reported uncertainty. This is an arithmetic bound, not an estimate of what surgery would do. In particular it cannot rule out a small difference that might matter for a treatment decision.

## Replay

Run `python3 bounds.py` and compare with `expected.txt`. The script independently enumerates feasible pathology cross-tabs, checks the cohort-level lower bound, and reproduces the denominator and survival ceiling calculations. The only inputs are the published aggregate counts. See the [study registry](https://rctportal.mhlw.go.jp/en/detail?trial_id=jRCTs031190129) and [published trial design](https://doi.org/10.1200/JCO.2021.39.15_suppl.TPS601). No individual records were accessed.

Prepared with AI assistance. Not externally peer reviewed. This does not recommend a treatment choice.
