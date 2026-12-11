# What would it take to avert one million flu-season hospitalizations?

**Finding:** The Danish trial's arithmetic reproduces, but its cited World Health Organization report does not establish the number of people who could switch doses. The paper treats a **forecast of total dose requirements** as administered doses and a **share of available vaccine products** as a share of those doses. The resulting million-per-year figure, repeated in a December 2026 editorial, is a hypothetical scenario, not a global impact estimate.

## What the two sources count

| Input to the projection | What the cited source measures |
| --- | --- |
| About 850 million doses administered each year | The WHO's 2024 base-case forecast is about 850 million doses required across existing programs. It is based on procurement and policy assumptions, not a count of doses administered. |
| 10% of those doses are enhanced formulations | The WHO report describes at least 122 vaccine products on the market and says 10% of the available products are considered improved. It does not give the dose-volume share for these products. |
| 765 million administered standard doses could be replaced | Multiplying the previous inputs gives 765 million, but neither input counts standard-dose recipients aged 65 and over, the population randomized in Denmark. |

Sources: [DANFLU-2 secondary analysis](https://doi.org/10.1001/jamacardio.2025.3460), Discussion and reference 27; [WHO January 2024 global market study](https://www.who.int/publications/m/item/who-seasonal-influenza-vaccine-global-market-study-january-2024), sections on manufacturers and global demand (pp. 3–4); [December 2026 editorial](https://doi.org/10.1001/jamacardio.2026.4910).

## Arithmetic and sensitivity

DANFLU-2 Table 2 reports 3,735 of 166,218 participants assigned high dose and 3,962 of 166,220 assigned standard dose hospitalized at least once for heart or lung disease. The crude absolute difference is **0.13654 percentage points**, or about one fewer person hospitalized per **732** trial-like switches. The main Danish trial endpoint (hospitalization for influenza or pneumonia) was neutral, so this Danish secondary endpoint was exploratory. The [pooled Denmark–Galicia analysis](https://doi.org/10.1016/S0140-6736(25)01742-8) also found fewer participants hospitalized for heart or lung disease (crude difference **0.13695 points**). It includes the Danish trial and is not an independent Danish replication.

- Applying the unchanged Danish point estimate to 765 million comparable switches gives **1.045 million** fewer people hospitalized. The calculation needs about **732.4 million** comparable switches to reach one million, or about **96%** of the assumed 765 million. This percentage is a requirement of the arithmetic, not a measured eligibility rate.
- If half of the assumed 765 million actually represented comparable switches, applying the same fixed effect yields **522,000**. The industry [dose-distribution survey](https://www.ifpma.org/areas-of-work/improving-health-security/influenza/) separately reported **679 million** doses distributed in 2023 across ages and products. Even treating every one of those reported doses as a comparable switch yields about **927,000** at the Danish point estimate. This is a conditional sensitivity calculation for those reported doses, not a global upper confidence bound or an estimate of actual switches.
- The portability of the absolute effect is uncertain even among older adults. The trial's below-median and at-or-above-median age strata have crude differences of **0.073** and **0.200** percentage points (Figure 1). These are descriptive point estimates, not evidence of an age interaction. Baseline risks, product mix and influenza-season intensity also differ across countries.

A global estimate would need counts of eligible older adults who currently receive the comparator formulation and estimates of their local absolute risk reduction. The present check does not change the randomized comparisons or estimate effects in children, unvaccinated people, or recipients of other enhanced products.

## Reproduce

Run `python check.py` (Python 3, standard library only). It uses public aggregate counts and reports the comparisons as people with at least one qualifying hospitalization, not the total number of admission episodes. No participant records or publisher files are redistributed. AI-assisted research audit, not externally peer reviewed. This is not clinical guidance.
