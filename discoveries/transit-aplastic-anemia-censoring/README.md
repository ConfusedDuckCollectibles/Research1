# TransIT: can four withdrawals explain the apparent transplant benefit?

**Not under a conventional reading of the published survival estimates.** In a sensitivity analysis deliberately unfavorable to immediate transplantation, accounting for the four reported withdrawals still leaves a 36.9 percentage-point gap in 12-month failure-free survival. That is not an overall-survival benefit or proof of greater long-term recovery.

## What the trial measured

The [ASH late-breaking abstract](https://onlineprogram.hematology.org/paper-details.aspx?pid=695636) reports a randomized trial in children and young adults with newly diagnosed severe aplastic anemia and suitably matched unrelated donors. The study closed early with 53 participants. Twelve-month intention-to-treat failure-free survival was 87.4% (95% CI 65.7–95.8) among 27 assigned to bone marrow transplant (BMT), versus 39.1% (19.9–58.0) among 26 assigned to immunosuppressive therapy (IST). Two participants withdrew consent in each arm; two assigned to BMT received IST instead after donor delays.

The [trial registry](https://clinicaltrials.gov/study/NCT05600426) defines the primary event as a recommendation for another definitive treatment **or** death from any cause. Actual initiation of another treatment is a separate outcome. The abstract describes recommendation as the failure criterion and reports only one observed death in each arm, but does not say which deaths entered the primary calculation or when. This matters because clinicians knew what treatment a patient received, and a recommendation is not the same as objective blood-count recovery or receipt of rescue treatment.

## What the published numbers imply, conditionally

We enumerated all possible sequences of event and censoring steps through the last event used for the 12-month estimate. This uses standard Kaplan–Meier estimates and two-sided Greenwood log–log intervals with a normal 1.96 critical value. At each risk set of size r, a single event multiplies survival by (r−1)/r and adds 1/[r(r−1)] to Greenwood's sum; a censor only reduces the risk set. Tied events at one risk set give the same product and summed Greenwood term as one uninterrupted run of events.

| Estimate check | BMT assignment | IST assignment |
| --- | --- | --- |
| Consistent with both 12-month intervals rounded to tenths | 3 events; 5 censors through the last event | 14 events; 3 censors through the last event |
| If the printed IST upper limit of 58 is rounded to a whole percent | Same | 14 or 15 events; only 14 if at least two censors precede the first event |

These are compatible counts **under the stated confidence-interval method**, not a reconstruction of patient records. The abstract does not document the interval method or whether the withdrawals were the first two censors. Times and censoring after the last event are unobserved. The four-withdrawal calculation below is conditional on those withdrawals being the first two censors in each arm.

| Sensitivity calculation | BMT | IST | Difference |
| --- | ---: | ---: | ---: |
| Treat both early BMT withdrawals as immediate failures; retain both IST withdrawals as failure-free through 12 months; leave other risk-set changes as reported | 80.93% | 44.00% | **+36.93 pp** |
| Fixed-denominator stress test: all five BMT censors through the last event are failures; all three comparable IST censors are failure-free; assume no further unobserved failures | 19/27 = 70.37% | 12/26 = 46.15% | **+24.22 pp** |

Under the latter fixed-denominator scenario, six more unobserved BMT failures would leave +1.99 pp; seven would reverse the direction to −1.71 pp. The abstract does not give enough risk-table information to determine how many late censored outcomes could exist. These exercises address a specific explanation, not all informative censoring, recommendation bias, or sampling uncertainty.

A separate arithmetic flag: if the BMT as-treated group has 23 patients as described, 95.7% requires one event with all 23 at risk under ordinary Kaplan–Meier. Its standard log–log interval is 72.9–99.4%, rather than the printed 72.3–99.4%. This need not be a typo: an alternative confidence-interval method, a different analysis convention, or another reporting detail may explain it. It does not invalidate the randomized analysis.

## What would resolve the remaining questions

A full report would ideally show numbers at risk and censor counts at 12 months, identify what counted as the first event by randomized arm, and report actual rescue treatment, blood-count recovery, severe complications, quality of life, and longer survival. This audit uses only public aggregate numbers. It does not compare clinical strategies for a particular patient.

Run `node audit.mjs`. The independent C++17 checker collapses whole event runs using the telescoping Greenwood identity: `c++ -O3 -std=c++17 verify.cpp -o verify && ./verify`. See [output](results.txt).
