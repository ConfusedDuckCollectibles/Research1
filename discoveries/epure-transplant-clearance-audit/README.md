# EPURE kidney-transplant trial: formula and missing-outcome checks

The [EPURE randomized trial](https://jamanetwork.com/journals/jamanetworkopen/fullarticle/2857488) did not establish that eplerenone improved kidney filtration at three months. Its primary estimate was a Hodges–Lehmann difference of **+1.9 mL/min/1.73 m²** (95% CI **−4.0 to +7.6**). We checked two separate reproducibility questions. Neither changes that conclusion.

## The printed protocol omits a square

The [2018 public protocol, “Study outcomes”](https://link.springer.com/article/10.1186/s13063-018-2956-1) gives the early-distribution correction as (0.990778 C-0.001218 C), where (C) is the one-compartment clearance. The [European Kidney Function Consortium formula](https://orbi.uliege.be/bitstream/2268/322167/1/EbertKI2024.pdf#page=10) and an [independent iohexol comparison](https://pmc.ncbi.nlm.nih.gov/articles/PMC8101203/) instead use (0.990778 C-0.001218 C^2) for the named Bröchner–Mortensen correction. For a hypothetical unindexed clearance of 50 mL/min, those expressions return **49.478** and **46.494** mL/min. The trial report describes the measurement but does not print that calculation. This is a discrepancy in the public protocol, **not evidence that trial staff used the wrong formula**. The protocol and [trial registry](https://clinicaltrials.gov/study/NCT02490904) agree on the three-month measurement as the primary outcome. We did not have trial-level readings or implementation code.

## What the secondary outcome does and does not show

Figure 1 and the HTML version of Table 3 give **8/61 vs 14/58** for dialysis dependence or low filtration at three months. The risk ratio is **0.543** (published 95% CI **0.25–1.20**). The Figure 1 analysis groups numbered 69 and 63; the secondary-outcome denominators equal those with valid clearance plus those on dialysis. They leave out four and two deaths, and four and three invalid measurements, respectively. The paper handled these cases differently in the primary analysis, which used fixed low values for death or dialysis and estimated filtration for invalid readings. The authors treated secondary results as exploratory.

We exhaustively assigned the unclassified cases either outcome. Differences below are eplerenone minus placebo in percentage points. The two death-inclusive rows are sensitivity outcomes defined here, not published endpoints.

| Population and endpoint | Ascertainable events / all in group, eplerenone vs placebo | Unclassified, eplerenone / placebo | Possible risk difference |
|---|---:|---:|---:|
| Same nondeath endpoint, among survivors in the paper’s analysis set | 8/65 vs 14/61 | 4 / 3 | **−15.56 to −4.49 pp** |
| Add death in the paper’s analysis set | 12/69 vs 16/63 | 4 / 3 | **−12.77 to −2.21 pp** |
| Add death or early graft loss, and restore all randomized participants who received a transplant | 13/71 vs 17/70 | 5 / 9 | **−18.83 to +1.07 pp** |

The direction of the observed comparison survives every completion of the missing outcomes **within the paper’s analysis set**, but can reverse after restoring excluded transplant recipients in the expanded composite. These are missing-data bounds on **sample proportions**, not confidence intervals, and the expanded population conditions on receipt of a transplant after randomization. None of the checks establishes a treatment benefit.

Reproduce with `python3 audit.py` and compare with [results.txt](results.txt). [Aggregates](aggregates.json) are from the published Figure 1 and HTML Table 3; the code independently checks the risk-ratio interval and all the missing-outcome bounds. No patient-level records are used.
