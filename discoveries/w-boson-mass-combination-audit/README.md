# Two checks on the May 2026 W-boson mass combination

The May 2026 working-group note gives a fit statistic and probability that do not match for the combination including CDF. It also gives two different ATLAS inputs. Only the values in its figure recover the recommended world average from the printed weights. Neither check shows that the recommended mass should change or that the CDF disagreement goes away.

## 1. The all-experiment probability cannot be reproduced from the printed statistic

Table 1, final row, gives chi-square **20.4** for **5** degrees of freedom and a compatibility probability of **0.06%**. The chi-square upper-tail probability for those inputs is **0.10511%**. Allowing the statistic to round to 20.4 gives **0.10286% to 0.10741%**, which does not intersect the range that would round to 0.06%. A probability of exactly 0.06% at five degrees of freedom would instead imply a statistic of about **21.689**.

The [2026 Particle Data Group W-mass review](https://pdg.lbl.gov/2026/reviews/rpp2026-rev-w-mass.pdf#page=2) repeats 0.06% and cites the working-group note. The [earlier March workshop slides](https://indico.cern.ch/event/1615651/contributions/6818997/attachments/3229241/5756209/AP_CMSPrecisionEWKWorkshop_20260302.pdf#page=21) show 20.4, 5 and 0.11% for the preliminary mass-only CT18 combination. This is a consistency check, not evidence that the statistic rather than the probability is the authoritative number. Either cited probability still indicates poor compatibility.

## 2. The figure, not the input list, reproduces the world average

The note's page 2 text lists the ATLAS value as **80,366.5 ± 15.9 MeV**; Figure 1 on page 3 shows **80,362.0 ± 16.2 MeV**. D0 also differs by 0.1 MeV between the two displays. Using the five normalized BLUE weights printed in Table 2:

| Values read from | Weighted mass (MeV) | Conservative rounding interval (MeV) |
| --- | ---: | ---: |
| Page 2 input list | 80,363.4732 | 80,363.3797 to 80,363.5672 |
| Figure 1 | 80,362.5277 | 80,362.4582 to 80,362.5972 |

The recommended **80,362.5 MeV** rounds from a mass between 80,362.45 and 80,362.55 MeV. The input-list interval misses it; the figure values give a point estimate that rounds to the recommendation. This is consistent with the figure values being the operational inputs. It does not establish why the displays differ, reproduce the covariance fit, or imply a change to the world average. The [original ATLAS publication](https://arxiv.org/abs/2403.15085) reports the same mass and error seen in the note's input list.

## Reproduce

Run `python3 verify.py`; no external dependencies. The script checks the chi-square tail using both a closed form and numerical integration. It computes weighted masses and allows for rounding of every listed mass and every weight, imposing the normalized-weight constraint in the bound. In particular, the LEP mass printed with no decimal on page 2 is allowed ±0.5 MeV.

Source: [LHC–Tevatron W-Mass Working Group, May 7, 2026](https://twiki.cern.ch/twiki/pub/LHCPhysics/LHC-TEV-MWWG/update_May2026.pdf), pp. 2–3. Audited PDF SHA-256: `d6bd356b8ab7a8139024a96d7a0c432cdf307bd02701b9d052d40846a411fad3`. This is an independent document audit; the collaboration fit and its physical interpretation were not reanalyzed.

Prepared with AI assistance and independently checked with two numerical implementations. No external peer review has been obtained.
