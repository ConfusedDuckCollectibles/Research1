# Removing the mixed comparator does not erase the 12-month Krascendo 1 point advantage

**Evidence audit, not a new trial or a clinical recommendation.** The lung-cancer trial compared divarasib with a group receiving either sotorasib or adagrasib. We asked whether the smaller, adagrasib-intended group could explain the ordering of the published 12-month estimates. Using the reported risk counts and conservatively read Kaplan–Meier curves, the answer is no for both survival and progression-free survival. This is a bound on **sample point estimates**, not a subgroup confidence interval or hypothesis test.

| 12-month endpoint | Published pooled divarasib vs control | Lower bound for divarasib vs upper bound for control after removal | Difference, rounded downward |
| --- | ---: | ---: | ---: |
| Overall survival | 67.1% vs 49.2% | 63.01% vs 59.03% | 3.98 percentage points |
| Alive without progression by blinded review | 43.9% vs 24.0% | 36.03% vs 35.01% | 1.02 percentage points |

## Inputs and scope

[Skoulidis et al., NEJM, DOI 10.1056/NEJMoa2605703](https://doi.org/10.1056/NEJMoa2605703), Methods, Table 1, and Figures 1 (progression-free survival) and 2 (overall survival); [open article copy](https://inrepo02.dkfz.de/record/317262/files/NEJMoa2605703.pdf). The intended control was determined before randomization and used for stratification. For the intended-sotorasib comparison retain 153 of 167 assigned divarasib and 156 of 171 assigned control. The analysis allows deletion of *any* 14 and 15 records, respectively, without assuming independent censoring between the intended-comparator groups or fitting a mixture of survival curves.

[Chugai's reproduction of the ESMO graphs, page 13](https://www.chugai-pharm.co.jp/cont_file_dl.php?f=FILE_5_77.pdf&rep=137%2C77&src=%5B%250%5D%2C%5B%251%5D#page=13) supplies the plotted survival bands. Source PDF SHA-256: `bffa1af791438b9eaeb084e86cb3d2bce13f3e1e78c917b2576bb5f140c643a3`. Figure coordinate references (PyMuPDF extracted images, xref 93 for OS and 94 for PFS): OS plot axes at x=103 and 876 for months 0 and 21, y=128 and 432 for 100% and 0%; PFS x=145 and 975, y=101 and 428. These are step-height bands, not patient-level reconstructions. Short censor ticks and colored labels are not steps. To allow for ties at the landmark and pixel reading, the upper bands cover the curve immediately **before** each landmark, while the lower bands cover the curve at or just after it; the terminal lower and terminal upper come from the printed estimates with 0.05 percentage point rounding. For example, control PFS is below 28% before month 12, and divarasib PFS is below 46% before month 12. The code contains the full bands and risk table used.

## Derivation

Write a tied event with count d at risk R as the product of single-event factors f(u)=(u−1)/u for u=R,R−1,…,R−d+1; same-time censoring follows the event block. Endpoints use (start,end] intervals. Given a reported at-risk count R at the landmark, a lower bound L on its survival and an upper bound U on survival immediately before it, there are at least ceil(R L/U) still at risk after the event block and before any censoring at that time. This remains conservative if the displayed count is taken after the tied removals. Denote such a lower bound by r. The reported count also bounds the risk from above in the following interval.

**Lower bound after deleting k rows.** At every retained event with original risk u, at least u−k remain. Inserting the factors for deleted events at that same pessimistic risk can only further reduce the product. For any interval whose ending risk floor is r, the resulting product is at least the original interval product to the power a(r+1,k), with a(u,k)=log f(u−k)/log f(u). The exponent decreases with u: a(u,k) is the positive weighted mean of the decreasing function x/(x−k) on [u−1,u], with weights 1/x. Use the maximum exponent in each interval.

**Upper bound after deleting k rows.** Split the deleted rows by the interval in which their event or censor occurred, including a fifth bucket after month 12. In an interval with d deletions and F scheduled for later, every retained event loses at least F from its risk. If M bounds the largest original risk in the interval, then the log exponent is at least a(M,F). Removing d event factors from the original product increases it by at most (r+d)/r: counted backward the jth removed event had risk at least r+j, and the reciprocals telescope. Thus the new interval product is no more than (original interval product × (r+d)/r)^a(M,F). Multiply these and maximize over all bucket compositions. Expanding the original interval products into ratios of landmark survivals gives powers of each landmark survival; positive powers use the upper band and negative powers use the lower band. This yields a conservative relaxation, not a claim the extrema can be realized jointly.

## Replay and limits

Run `python3 replay.py`; no external dependencies. The script enumerates all allocations of the 15 control deletions and checks the bounds against exact rational Kaplan–Meier products on 5,152 synthetic deletion cases, including tied events and censors. The landmark arithmetic uses binary floating point with rounding margins far wider than machine precision.

No individual trial records were accessed. These bounds do not establish the true treatment effect, survival significance in this subgroup, a benefit relative to adagrasib, generalization beyond this trial, or a treatment recommendation. This independent audit has not been peer reviewed.
