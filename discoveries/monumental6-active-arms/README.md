# MonumenTAL-6: disease control, survival and infection in the two active arms

The two experimental regimens were assigned at random in the **same** trial. At one year, **15.5 more people per 100** were alive without progression on teclistamab plus talquetamab (Tec+Tal) than on talquetamab plus pomalidomide (Tal+Pom). The corresponding difference in overall survival was **2.5 per 100**, with uncertainty that includes no difference. Severe infections were reported more often on Tec+Tal in this interim dataset. That observed ordering cannot be reversed just by assigning different outcomes to the participants left out of the inferred safety denominators; it does not establish an excess infection risk at equal follow-up.

Source: [the investigators' ASH Abstract 426](https://onlineprogram.hematology.org/paper-details.aspx?pid=692431), [NCT06208150](https://clinicaltrials.gov/study/NCT06208150). Median follow-up was 13.4 months. This is an independent exploratory analysis of public aggregates, not a prespecified active-arm test or a treatment recommendation. It is about MonumenTAL-6, not the separate MonumenTAL-3 regimen in the [FDA's December 10 announcement](https://www.fda.gov/drugs/cancer-approvals/fda-approves-two-additional-multiple-myeloma-indications-talquetamab-tgvs).

## Compare the active arms directly

| At one year | Tec+Tal | Tal+Pom | Investigators’ choice (EPd/PVd) |
|--|--:|--:|--:|
| Alive without progression | 88.6% | 73.1% | 30.4% |
| Alive, whether or not progression had occurred | 91.3% | 88.8% | 79.6% |
| Estimated alive **after** progression, from the difference of the two curves | 2.7% | 15.7% | 49.2% |

The last row is the difference between the two published estimates, not a direct count of distinct patients or a separately fitted endpoint. Its interpretation assumes both survival estimates target the same randomized cohort and time horizon, and that their respective censoring assumptions hold.

Using only the two arm-specific published 95% intervals for each endpoint, if both cover, the direct active-arm progression-free difference lies between **+5.3 and +25.4 percentage points** by subtracting opposite endpoints. The overall-survival difference can be **−5.3 to +10.4** on the same calculation. Each such range has at least 90% joint coverage if the two component intervals each cover at 95%; this is not a multiplicity-adjusted testing claim. The conclusion also holds in an exploratory conventional log-log interval reconstruction (`check.py`), which is not the investigators’ analysis. The result does not change either reported comparison with the control group.

## How much does the safety denominator matter?

The abstract reports rounded safety percentages without denominators next to those figures. If the reported safety percentages within each arm use a common denominator, rounding to one decimal place leaves exactly one possible denominator per arm: **271, 280 and 266**, versus **278, 282 and 278** assigned. That implies **86, 71 and 66** people with grade 3/4 infections and **3, 4 and 3** with grade 5 infections. These are inferred counts, not separately verified individual records.

| Excess on Tec+Tal, percentage points | vs Tal+Pom | vs EPd/PVd |
|--|--:|--:|
| Grade 3/4, allowing any outcomes for the people outside the inferred safety set | +5.05 to +8.28 | +2.88 to +9.71 |
| Grade 3–5, also allowing any overlap of grade 3/4 and grade 5 within each arm | +3.63 to +9.36 | +1.80 to +10.79 |

These are arithmetic bounds for completing **this dataset under its event-reporting scheme**, not confidence intervals. The grade 3/4 treated-count Fisher checks are exploratory (P = 0.109 vs Tal+Pom and P = 0.085 vs EPd/PVd), and do not establish a population difference or equivalence. Treatment exposure, infection ascertainment, competing death, timing, and prior treatment can differ between arms. The abstract does not identify a common follow-up severe-infection risk or the individual overlap of infection with progression. The absolute efficacy results are fixed-time survival estimates; the safety percentages are not described as fixed one-year risks. They should not be subtracted as if they described a net clinical outcome.

## Reproduce

Run `python3 check.py`; inputs are public aggregate margins transcribed from the investigator abstract in `counts.json`. The script enumerates every common safety denominator up to the randomized count, checks leave-one-percentage-out uniqueness among denominators within 35 of the assigned size, and independently enumerates all feasible overlap and missing-count assignments. Decimal rounding and SciPy's Fisher test were separate cross-checks. `results.txt` records the base run. No individual outcomes, trial records, protected data, or third-party figures are supplied.

AI-assisted and numerically cross-checked; not independently peer reviewed.
