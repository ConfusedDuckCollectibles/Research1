# A-CLOSE: the composite point estimate flips with a small change in event weights

In the [A-CLOSE randomized trial](https://doi.org/10.1056/NEJMoa2608533), clopidogrel alone met the prespecified noninferiority criterion for a composite that counts each patient once if they had a qualifying bleeding or ischemic-composite event. The trial already reported the opposing directions of those outcomes. This audit recovers the overlap from the published counts and asks how much weighting changes the **observed** contrast. It does not replace the primary analysis, set a clinical preference, or recommend a treatment.

All counts come from the [article abstract](https://pubmed.ncbi.nlm.nih.gov/42670964/). The trial's ischemic composite includes all-cause death, myocardial infarction, stent thrombosis and stroke; the bleeding composite includes BARC 2, 3 or 5. With the same follow-up horizon and primary endpoint defined as their union, inclusion–exclusion reconstructs the following table of **reported** events, not previously unpublished records.

| Reported outcome through 24 months | Clopidogrel alone (1,601) | Extended clopidogrel plus aspirin (1,602) |
|:--|--:|--:|
| Neither | 1,521 | 1,521 |
| Bleeding composite only | 20 | 55 |
| Ischemic composite only | 52 | 16 |
| Both | 8 | 10 |

The separation is not driven by how people who had both are counted. The excess in ischemic-composite events **without** a qualifying bleed was 2.249 percentage points; the reduction in bleeding events **without** an ischemic-composite event was 2.184 points. This does not prove a mechanism for the ischemic events or imply a person's outcome under the other treatment.

## Scoring and uncertainty

Assign a qualifying bleeding event one unit of burden and the reported ischemic-composite event r units. First count only the higher weight when both occurred; at r=1 this recovers the original composite **counts**. In that observed table, the point estimate switches from less burden on clopidogrel alone to more burden at **r=1.02791** (2.8% higher). If both outcomes are counted additively, the switch is at **r=1.08652** (8.7% higher). These are arithmetic break-even points for the observed data, not estimated patient valuations or clinical thresholds, and they do not claim statistical superiority at those weights.

| Ischemic-to-bleeding weight | Higher-weight score difference per 100 (95% Wald interval) | Additive score difference per 100 (95% Wald interval) |
|--:|--:|--:|
| 1 | −0.059 (−1.573 to 1.454) | −0.184 (−1.937 to 1.569) |
| 1.25 | +0.472 (−1.255 to 2.199) | +0.347 (−1.626 to 2.321) |
| 1.5 | +1.003 (−0.954 to 2.960) | +0.879 (−1.329 to 3.086) |
| 2 | +2.065 (−0.382 to 4.513) | +1.941 (−0.760 to 4.642) |
| 3 | +4.190 (+0.699 to +7.681) | +4.066 (+0.321 to +7.810) |

Positive values indicate more scored burden in the monotherapy arm. Exact complete-randomization benchmarks at weight 2 give two-sided p=0.0993 and 0.1608; at weight 3 they give 0.0187 and 0.0335, respectively. The exact calculation conditions on the pooled score counts and exhausts possible reallocations to the two arm sizes; the sum of integer allocation counts is verified against the binomial denominator. Those are **exploratory** benchmarks under complete randomization of observed scores, not reproduction of the trial's assignment procedure, time-to-event estimands, censoring adjustment or multiplicity control. No outcome-severity equivalence within the two categories is established. The study was open-label and involved a selected population one year after drug-eluting stent placement.

Run `python3 replay.py` using only the standard library. It checks the joint counts by inclusion–exclusion, computes both thresholds exactly with rational arithmetic, and replays all unadjusted intervals and exact benchmarks in [results.txt](results.txt).
