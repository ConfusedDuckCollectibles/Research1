# LOTIS-5: the age mix does not account for the recorded fatal-event gap

LOTIS-5 was a randomized lymphoma trial comparing loncastuximab tesirine plus rituximab (Lonca-R) with R-GemOx. The study reported better progression-free survival with Lonca-R and no statistically significant overall-survival difference at that analysis. The safety comparison changes direction between its two reporting windows. This check asks a narrower question: **can the imbalance in how many treated patients were 75 or older explain the excess of fatal events recorded in the protocol window?** Not for any age-by-arm denominator consistent with the public counts.

## What the denominators can and cannot change

The sponsor's June presentation reports **27 of 204** treated Lonca-R patients and **9 of 197** treated R-GemOx patients with a grade 5 (fatal) treatment-emergent adverse event in the protocol window. Of those patients, **16 versus 2** were at least 75; **11 versus 7** were younger. The randomized arms had 210 patients each, including 87 and 79 aged 75 or older. Even without knowing the ages of the six and thirteen people left out of the treated safety populations, the older treated denominators cannot be outside **81–87** and **66–79**, respectively.

| Comparison, Lonca-R minus R-GemOx | Range across allowed denominators |
|---|---:|
| Observed fatal-event risk difference, age 75+ | **+15.36 to +17.22 percentage points** |
| Observed fatal-event risk difference, younger than 75 | **+3.01 to +4.06 points** |
| Risk difference after giving both arms the same age mix | **+8.37 to +8.79 points** |
| Contribution of the two-bin age imbalance in a symmetric decomposition | **−0.015 to +0.305 points** |

The common age mix is the pooled randomized cohort, 166 of 420 aged 75 or older. The crude treated-arm gap was **+8.67 points**. In the last row, the difference between the arms' older shares is multiplied by the difference between the older and younger risks averaged across arms. It separates the two-bin composition term from the within-bin differences exactly. It is not an adjustment for more detailed age, illness severity, exposure, or switching. The intervals in the table are arithmetic bounds, not confidence intervals.

A source-detail check: slide 20 prints **36.7%** for the share of treated control patients aged 75 or older; no integer divided by 197 rounds to 36.7% at one decimal place. The calculation uses the randomized age counts and confirmed safety denominators instead of assuming what that label meant. The result does not depend on resolving the discrepancy.

## What changes when the window is shortened

The December ASH abstract reports **1.5% versus 3%** in its shorter, 30-day post-treatment window. If those rates use the same treated denominators, **3 versus 5–6 patients** are compatible with the printed precision. If 3% means 3.0%, the control count is six. Under the additional condition that the shorter analysis is nested in the protocol analysis, the longer window adds **24 versus 3–4** recorded fatal events. The **20–21 excess** events it adds include **at least 11** among people 75 or older and **at least four** among younger people, whatever the unreported short-window age split. The abstract does not fully specify whether both analyses apply identical censoring at treatment switch; without nesting, the set difference cannot be interpreted as timing.

The protocol analysis stopped recording treatment-emergent events at the earlier of 105 days after the last dose or the start of a new lymphoma therapy. The arms differed in time under observation and in treatment switching. A fatal event recorded during that window is not necessarily attributed to treatment. These checks do **not** resolve causation, imply a fixed-time all-cause mortality difference, or compare benefit and harm for an individual patient. The needed next table crosses event time, age, treatment switch, and cause using a common follow-up start and endpoint in both arms.

## Replay and sources

Run `python replay.py` (standard library only) and compare [expected.txt](expected.txt). The 98 denominator pairs and the possible short-window assignments use only published aggregate counts. No patient records or source files are reproduced. An independent direct arithmetic implementation checked the age and timing extrema. This note has not been externally peer reviewed.

- [ADC Therapeutics June LOTIS-5 deck, slides 8, 17 and 20](https://filecache.investorroom.com/mr5ir_adctherapeutics/159/LOTIS-5%20Topline%20Results%20060326FINAL.pdf), February 16, 2026 cutoff.
- [ASH 2026 abstract 920](https://onlineprogram.hematology.org/paper-details.aspx?pid=684777) for the December short-window comparison and trial endpoints; [trial registry NCT04384484](https://clinicaltrials.gov/study/NCT04384484).
