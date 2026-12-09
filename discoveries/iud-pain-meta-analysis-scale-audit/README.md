# Three impossible inputs in a meta-analysis of pain during IUD placement

**The new meta-analysis used three standard deviations that no sample on its 0–10 pain scale could produce. The average benefit at IUD insertion still holds in a sensitivity analysis without the affected trial; the evidence across all procedure stages is less uniform.** This is an aggregate-data and statistical audit, not individual medical advice or a reassessment of the original trial’s participants.

## Where the impossible numbers came from

[Figure 2 in Roger et al., JAMA Network Open (Dec 8, 2026)](https://doi.org/10.1001/jamanetworkopen.2026.47913) pools eight randomized trials. The authors note that the standard deviations for [Akers et al.](https://doi.org/10.1097/AOG.0000000000002242) were estimated and sometimes large. Their [released workbook and analysis](https://github.com/jackieroger/meta_analysis_paper/tree/90d3b7157a1ac3ae23582936bfaffccf9bebfd1f) show what happened: substitute the published median for the mean, then treat the width of the **median’s** 95% confidence interval as if it were a **mean’s** normal confidence interval. Multiplying the inferred standard error by the square root of the arm size produces the number used as the sample SD.

A median’s uncertainty depends on the probability density near the middle; it is not a measurement of the dispersion of individual scores. More concretely, for scores $x$ in $[0,10]$, $x^2\le10x$, so the sample SD is bounded by $\sqrt{\frac{n}{n-1}\bar x(10-\bar x)}\le5\sqrt{\frac{n}{n-1}}$. That second bound does **not** depend on assuming the median equals the mean.

| Akers trial row | Patients | SD used in the pooling | Largest possible sample SD, whatever the mean |
| --- | ---: | ---: | ---: |
| Tenaculum placement, block arm | 47 | 6.03 | 5.05 |
| IUD insertion, block arm | 47 | 6.65 | 5.05 |
| Five minutes after placement, sham arm | 48 | 5.66 | 5.05 |

For example, the insertion arm’s median interval is 20–58 on the 0–100 scale. The conversion is $\sqrt{47}(58-20)/(2\cdot1.96\cdot10)=6.646$ on the 0–10 scale. At the mean proxy of 3.0, the maximum would be lower still (4.63). **This is a problem with converted inputs to the review, not with the original trial’s median results.** Akers reported insertion medians of 30.0 versus 71.5 on the 0–100 scale. That is direct evidence on a different estimand; it cannot be assumed to be a difference of means.

The [Dogan and Simsek primary report](https://doi.org/10.7860/JCDR/2017/25702.10854) separately lists a mean of 3.02, SD of 0.1 and range 3–4 for the block arm at five minutes, with 42 participants. If the displayed endpoints are literal, just requiring that at least one observation attain each endpoint implies a minimum SD of about 0.155. The publication may have rounded the extrema or used a different summary convention; we treat this as a separate sensitivity check, not a confirmed second raw-data error.

## What changes when the affected trial is left out?

We reproduce the original pooled means and normal-approximation intervals from the released workbook, including its conversions from other summaries, then omit the entire Akers trial from each step rather than clipping a standard deviation or treating a median as a mean. We use a random-effects model with restricted maximum likelihood and modified Hartung–Knapp intervals (a *t* critical value and a variance multiplier floored at one). Negative numbers mean lower average pain on the 0–10 scale.

| Procedure stage | Remaining trials | Pooled difference (modified 95% CI) |
| --- | ---: | ---: |
| Cervical instrument (tenaculum) placement | 5 | −1.61 (−3.37 to +0.15) |
| Uterine sounding | 2 | −1.98 (−3.75 to −0.20) |
| **IUD insertion** | **7** | **−1.71 (−2.70 to −0.72)** |
| Five minutes after insertion | 5 | −1.26 (−2.49 to −0.03) |
| Five minutes after insertion, also omit Dogan and Simsek | 4 | −1.37 (−3.17 to +0.42) |

For the insertion step, all seven remaining study estimates still favored the block, and each leave-one-out fit retained a modified upper confidence bound below zero. A prediction interval for the mean effect in another comparable study was much wider (−4.33 to +0.91); this estimate uses only seven trials and does not predict any particular patient’s pain. Restricting to the three remaining sham- or saline-controlled trials gave a point estimate of −2.45 with a modified interval of −5.21 to +0.30. That small subgroup is imprecise, not evidence the benefit occurs only in unblinded settings. The sounding result rests on two comparisons, with estimated heterogeneity on the zero boundary; the full three-study modified interval also includes zero. These are exploratory sensitivity analyses, not adjusted tests across procedure stages.

The endpoint for the procedure as a whole is different from an individual insertion-time score. [Mody et al. (2018)](https://pmc.ncbi.nlm.nih.gov/articles/PMC6438819/) and [Kirubarajan et al. (2026)](https://doi.org/10.1016/j.contraception.2026.111393) report lower medians for overall procedure pain with a block; Roger et al. already discuss both. We do not sum stage scores or pool those median comparisons without compatible uncertainty estimates. The most defensible reading is support for lower pain at insertion on average, with less certainty about every stage, the magnitude in a new setting, and what each person will experience.

## Replay

Run `python -B replay.py` with curl, NumPy, SciPy and openpyxl. The script fetches two pinned files from the authors’ public repository, verifies SHA-256 hashes, re-creates the conversions and checks, then runs the sensitivity fits. No paper, trial workbook, participant data, or authors’ analysis code is copied into this repository. [Numerical output](results.txt) reports all input means and standard errors as constructed for the fits, including predicted study-level intervals when there are at least three trials.
