# Bepranemab: checking the Alzheimer's trial's clinical and imaging results

**Independent check of public summary results, not externally peer reviewed.** The [TOGETHER phase 2 trial](https://pubmed.ncbi.nlm.nih.gov/43008775/) studied whether bepranemab slowed early Alzheimer's disease. Its main clinical endpoint did not show an improvement. The [published supplement](https://ars.els-cdn.com/content/image/1-s2.0-S1474442226003571-mmc1.pdf) lets readers check three narrower questions: whether the supplement's clinical plot matches the printed values, how sensitive an exploratory low-tau interaction is to shared controls, and how many participants could have both clinical and imaging measurements within the scan windows.

## 1. The trajectory is not a numerical copy of the primary results

| Week-80 worsening on CDR-SB | Primary report | Figure S2, embedded image | Figure S2, separate PDF rendering |
|---|---:|---:|---:|
| Placebo | 1.81 | 1.864 | 1.864 |
| Lower-dose arm | 1.85 | 1.981 | 1.980 |
| Higher-dose arm | 2.15 | 2.272 | 2.268 |

Digitizing the late line segment in Figure S2 gives differences of roughly **+0.12 and +0.41** compared with placebo. The abstract and Figure S3 give **+0.04** (95% CI −0.40 to +0.47) and **+0.34** (−0.09 to +0.78). These differences are larger than picking another pixel or rounding to two digits. The 80% versus 95% interval widths are not needed for this check: it uses the center trajectories. The source does not establish whether this reflects a different analysis, a figure version, or something else. Use the printed results, not the digitized trajectory, to report primary efficacy. Both summaries have the same central direction.

## 2. Pooling dose subgroups without their covariance overstates certainty

Figure S3's low-minus-high baseline-tau contrast on the clinical scale is −0.84 points for the lower dose (−0.89 minus −0.05) and −0.81 for the higher dose (−0.54 minus +0.27). These are exploratory contrasts from rounded figures, not the trial's fitted interaction. At equal weights and treating the disjoint strata as independent, the combined difference is −0.825. Its approximate 95% interval is [−1.54, −0.11] if the two dose contrasts within each stratum are treated as uncorrelated, and [−1.70, +0.05] at correlation 0.5. Under this sensitivity model the interval first includes zero at correlation **0.343**. Each dose is compared with the same placebo group, so zero covariance is not warranted; the public summaries do not give its actual value. The paper's fitted interaction model in Table S5 separately reports **p=0.39** for baseline tau by treatment on the primary clinical scale. This does not prove absence of a modifier, but the low-tau hint is not a confirmed selection rule.

## 3. Upper bound on patients with both a clinical endpoint and two on-window scans

The counts with at least one out-of-window PET scan are 105/152, 106/152 and 115/156, in the lower-dose, higher-dose and placebo arms. The complements, **47 + 46 + 41 = 134 of 460**, are an **upper bound**, not the number of paired complete records. Some of those participants can lack an interpretable scan or clinical measurement. With only the reported missing-data marginals, the distribution-free lower bound on jointly complete and on-window cases is zero. This does not invalidate the PET analysis, which used observations outside those windows. It means the public counts cannot tell readers how many patients link both endpoints on that common schedule, much less establish that a slower imaging change caused a better clinical outcome.

## Reproduce

Download the supplement for [DOI 10.1016/S1474-4422(26)00357-1](https://doi.org/10.1016/S1474-4422(26)00357-1), SHA-256 fd9f8b30dd90d90439b307897672acc24a13b65e67f31bebdfc745cc72898937. Run **python extract.py appendix.pdf** with NumPy, Pillow, PyMuPDF and Poppler. Both extractions fit the final line segments to avoid picking triangle and circle centers by hand. Run **python counts.py** for the sensitivity and bounds. The image is downloaded by the reader, not redistributed. No patient-level data or treatment recommendation. AI assisted with the analysis and code.
