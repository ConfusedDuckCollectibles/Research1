# The ALTERNATE survival intervals do not match its archived protocol

**Research1 reproducibility note, 10 December 2026.** In the [ALTERNATE presentation at SABCS, GS1-9](https://sabcs.org/events/2026/general-session-1-2/), the table of five-year recurrence-free survival gives seven confidence intervals with both ends below 100%. All seven are compatible with intervals symmetric on the **log-survival** scale. None is compatible with symmetry on the **log-minus-log** scale specified in the [archived protocol](https://knowledge.uchicago.edu/records/s1rcf-xmy92), even allowing for rounding. This changes how the reported precision can be reproduced, **not** the investigators' conclusion that the primary benchmark was not met.

## What was compared

- **Protocol:** Alliance A011106, update 12, dated 2 November 2021, Supplement 1 of [Ma et al.](https://doi.org/10.1001/jamaoncol.2023.6038), §13.7.2, page 72. It specifies a pointwise log-minus-log five-year interval. §13.5.2, page 70, specifies the one-sided 5% test against 90% and describes a planning scenario of 150 qualifying patients.
- **Presentation:** The category table has nine intervals. Two end at 100%, where clipping can hide the underlying symmetry; those are excluded. For example, 87.9% to 98.6% has a log-scale center of **93.10%**, matching the displayed estimate of 93.1%. On the log-minus-log scale its center is **95.82%**. The checker allows every displayed value to vary by half its last printed unit, and independently checks the log case by comparing products, without taking logs. The **93.1% table estimate** includes 96 people and is not the **93.0% primary estimate** in 93 people who did not receive adjuvant chemotherapy.
- **Primary result:** The abstract reports a one-sided lower bound of **88.5%** for the 93.0% estimate. Under the usual pointwise log-minus-log Kaplan–Meier interval with Greenwood variance, **no censoring pattern** in a cohort of 93 can give a lower bound that high at the reported estimate. The conservative maximum allowing rounding is **below 87.3%**. This is a bound, not an estimate of a corrected trial interval. Holding 93.0% fixed, even complete follow-up at the planned 150 provides a log-minus-log lower bound no higher than **88.64%**. Additional enrollment could also have changed the survival estimate; this is a precision check, not a prediction of what a larger study would have found.

## Why the primary bound holds

For each event time let `r` be the risk set, `d` the events, `S_before` the Kaplan–Meier estimate before that time, and `n` the starting cohort size. Since censoring reduces the risk set without reducing the estimate, `S_before ≥ r/n`. The Kaplan–Meier update implies `1/S_after − 1/S_before = d/[S_before(r−d)]`. Consequently the Greenwood contribution `d/[r(r−d)]` is at least `(1/S_after − 1/S_before)/n`. Summing telescopes to the variance bound `G ≥ (1/S − 1)/n`. The usual one-sided log-minus-log limit is `exp(log(S) * exp(z * sqrt(G) / -log(S)))`, which falls as `G` increases. The replay uses separate monotone bounds on the positive factors to cover the entire rounding interval for the primary estimate.

A later statistical analysis plan or a different interval construction could explain the discrepancy. No patient-level data, event histories, trial code or analysis plan after update 12 were used. This is not a chemotherapy benefit comparison: the qualifying cohort was selected after treatment and was not randomized to receive or omit postoperative chemotherapy. This note has not been externally peer reviewed.

## Replay

Download the organizer's public HTML and run the Python 3.11+ standard-library checker:

```sh
curl -fL https://sabcs.org/events/2026/general-session-1-2/ -o sabcs.html
python audit.py sabcs.html
```

See [expected output](results.txt). The protocol is `coi230081supp1_prod_1710962796.62752.pdf` inside the linked JAMA supplement archive; PDF SHA-256 `f0b722e070783f8e8624182f46ed4a299c27f0968428e2542f720d6bf9431d56`. No source files or slides are redistributed.
