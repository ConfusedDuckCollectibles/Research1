# Can patient mix explain the weaker control arm in HORIZON-Breast07?

**Not by reweighting any one of the three published baseline factors.** At two years, 35.3% of HORIZON’s control group was alive without recorded progression. In DESTINY-Breast09, the lowest control estimate among the six published subgroups was about **40.7%**. No reweighting by hormone-receptor status, de novo versus recurrent disease, or PIK3CA mutation status **alone** can reach 35.3% using those subgroup estimates. A constructed example shows that a change in the **joint** mix of the three factors can still do so.

This matters because the two trials compared different antibody–drug conjugates against versions of THP, the combination of a taxane, trastuzumab and pertuzumab. The two-year trial-specific progression-free survival gains were 40.8 points for rezetecan plus pertuzumab in HORIZON and 18.0 points for deruxtecan plus pertuzumab in DESTINY. Of the **22.8-point difference between those within-trial gaps**, 16.8 points come arithmetically from the different control estimates; the experimental arms differ by 6.0 points. This is **not** a head-to-head efficacy or safety comparison.

## Replayed control estimates

HORIZON’s estimates come from [SABCS abstract GS3-9](https://sabcs.org/events/2026/general-session-3-2/) and the subgroup curves from [Loibl et al., ESMO LBA18](https://datasourcebydaiichisankyo.com/documents/d/datahub/lba18_loibl_db-09_subgroups_esmo25_final) (slides 6, 8 and 10). Both trials used blinded central assessment of progression. The DESTINY values below are read from the curves, not newly estimated from patient data.

| THP control | 12 months | 18 months | 24 months |
| --- | ---: | ---: | ---: |
| HORIZON, all control participants | 64.2% | 45.6% | 35.3% |
| DESTINY, de novo | 75.8% | 64.1% | 57.6% |
| DESTINY, recurrent | 69.3% | 58.7% | 46.0% |
| DESTINY, hormone-receptor positive | 74.0% | 64.0% | 54.8% |
| DESTINY, hormone-receptor negative | 70.5% | 57.8% | 48.6% |
| DESTINY, PIK3CA mutation detected | 67.4% | 51.2% | 40.7% |
| DESTINY, PIK3CA mutation not detected | 74.6% | 65.6% | 57.0% |

Readings from the original vector paths and a separate Poppler rendering agreed within 0.2 percentage points. A one-factor standardized survival is a convex combination of the two displayed estimates for that factor, so it cannot go below both. This is a statement about the published **point estimates**, not a hypothesis test. For example HORIZON’s two-year interval is 28.1–42.6%, which overlaps the lowest extracted DESTINY point estimate. The PIK3CA strata cover all 387 DESTINY THP assignments (121/266).

**Why that does not rule out all case-mix explanations.** The trial team did not report all eight joint strata for these three factors. The exact arithmetic example in `witness.py` reproduces the released two-year subgroup estimates and pooled estimate within 0.12 percentage points. It holds the three individual baseline proportions and each joint stratum’s outcome probability fixed, yet obtains 35.3% by changing the relative frequencies of the joint strata. Every stratum has positive weight in both constructed populations. This is an example of what the published margins do not exclude, **not** an estimate of the actual trial populations.

**A separate check on endocrine therapy.** HORIZON prohibited concurrent endocrine therapy. The [FDA label](https://www.accessdata.fda.gov/drugsatfda_docs/label/2026/761139s039lbl.pdf#page=38) and [trial investigators](https://www.annalsofoncology.org/article/S0923-7534%2825%2904798-2/abstract) report use in 38.3% of DESTINY’s 209 hormone-receptor-positive THP assignments. That is 80 of 387 overall, not 38.3% of all controls. If that use by itself explained 16.8 points with everything else equal, it would have to change the two-year progression-free status of at least **81% of the ever-treated group**. Later starts and any opposing effects only make that arithmetic benchmark harder to reach. It is not an estimate of the effect of endocrine therapy; starting treatment was not randomized within the control arm.

## Reproduce

Download the [original ESMO PDF](https://datasourcebydaiichisankyo.com/documents/d/datahub/lba18_loibl_db-09_subgroups_esmo25_final) as `loibl.pdf` (SHA-256 `48305258af135a97b173551b839faeefc77e5c9b2911a65e2c855c220e845581`). In its directory:

```sh
python extract_vector.py                  # PyMuPDF
pdftoppm -f 6 -l 10 -r 144 -png loibl.pdf loo
python extract_raster.py                  # Pillow and NumPy
python witness.py                         # Python standard library only
```

Other differences include eligibility, geography, taxane choice, timing of endocrine exposure and follow-up. HORIZON was reported at a median 20.4 months of follow-up, shorter than the 24-month landmark. The original DESTINY report is [Tolaney et al.](https://doi.org/10.1056/NEJMoa2508668); [ASCO LBA1008](https://www.asco.org/abstracts-presentations/253126) supplies the reported pooled 24-month estimates. Neither isolated controls nor the synthetic example identifies the reason for the trial difference, a comparative survival effect, or an optimal treatment. This independent aggregate-data reanalysis has not been peer reviewed.
