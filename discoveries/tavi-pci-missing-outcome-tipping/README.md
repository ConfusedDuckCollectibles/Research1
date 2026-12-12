# How many missing outcomes would change the TAVI PCI trial’s statistical conclusion?

The TAVI PCI trial reported that replacing the valve first was noninferior to treating the coronary artery first for its one-year composite outcome. Its main analysis had outcomes for **936 of 986** randomized participants. In the authors' named sensitivity scenario, **20 of 25** unobserved valve-first outcomes and **5 of 25** unobserved PCI-first outcomes were counted as events. We reproduce that scenario and find it was near the trial’s confidence cutoff: **6.49 percentage points** versus the allowed **6.6**. Keeping the total at 25 hypothetical events but changing the split to **21 versus 4** gives **6.90 percentage points**, above that cutoff.

That is a stress test, not a claim that an actual outcome was miscounted. Across all 676 possible pairs of missing-event counts, the score test fails exactly when the valve-first arm has **at least 16 more missing events** than the PCI-first arm. With 25 missing in each arm, that's a difference of at least **64 percentage points** between the unobserved groups' event rates. All 676 point estimates stay below the 6.6-point margin. Only the statistical confidence test can fail under those completions.

| Counts imputed to the 50 missing outcomes, valve-first vs PCI-first | Estimated difference (percentage points) | Upper score confidence limit (percentage points) | Passes 6.6-point rule |
| --- | ---: | ---: | :---: |
| Main analysis, no imputation and missing participants excluded | −1.99 | 3.42 | Yes |
| 20 vs 5, authors' named scenario | +1.12 | 6.49 | Yes |
| 21 vs 4, same total events | +1.53 | 6.90 | No |
| 25 vs 0, most adverse completion | +3.15 | 8.52 | No |
| 25 vs 25, all missing participants have the event | −1.97 | 3.58 | Yes |

The 55 failing count pairs are **not** a probability. No distribution for missing outcomes is assumed. The sharp possible range of crude point differences after these completions is **−6.99 to +3.15 percentage points**. The worst confidence limit is not the corresponding point estimate. Neither endpoint redefinition nor unequal exposure to treatment after randomization is addressed here.

## Scope and replay

We transcribed 105/473 versus 112/463 from Table 3 of the [public author manuscript](https://eprints.gla.ac.uk/394951/1/394951.pdf), randomized denominators 498 versus 488 from Results, and the prespecified absolute margin and one-sided alpha from Methods. We also checked those trial totals against the [journal publication](https://doi.org/10.1056/NEJMoa2606924) and the [European Society of Cardiology trial release](https://www.escardio.org/news/press/press-releases/a-tavi-first-strategy-was-noninferior-to-a-pci-first-strategy-in-patients-with-severe-aortic-stenosis-and-concomitant-coronary-artery-disease/). The reconstruction matches the published main upper limit (3.4 points) and one-sided P value (0.0009 in the author manuscript). The authors explicitly performed their own missing-outcome sensitivity analysis. Our addition is the full completion boundary and its relation to their 20/5 split.

The test uses a Farrington–Manning score statistic at a fixed risk difference, fitting the control rate under that null with two independent numerical methods (likelihood score bisection and direct likelihood maximization). The upper limit inverts the same statistic. The aggregate-count envelope is also calculated twice, by exact rational endpoints and enumeration. Run `bash replay.sh` with Python 3. No participant-level information, simulated participant histories, or copyrighted source PDFs are included. The analysis does not reproduce time-to-event, per-protocol, or secondary outcomes, and says nothing about which procedure an individual should get. This follow-up was prepared with AI assistance and has not been externally peer reviewed.
