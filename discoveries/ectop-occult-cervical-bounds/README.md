# What does thoracic nodal status tell us about occult cervical disease?

In ECTOP-2002, chest-node positivity was associated with the paper's combined measure of neck involvement. But the study directly examined neck nodes at surgery **only in the three-field arm**; cervical recurrence was observed in both arms. The published regression on their union is not a diagnostic test of what was present at surgery.

Using just the released aggregate margins, we recover **sharp bounds** for the cleanly ascertained surgical pathology comparison. In the 200-patient three-field arm, **20 to 36 of the 43** pathologically positive neck cases had positive thoracic nodes. The marker is enriched for occult neck disease even after separating the endpoints, but its sensitivity is not established more precisely than **46.5%–83.7%**, and a negative chest result is compatible with **5.3%–17.6%** neck pathology in this cohort. These are compatible counts, not sampling intervals or a rule for selecting surgery.

Primary source: [Zhang et al., Cancer Communications, 2026](https://doi.org/10.34133/cancomm.0076), [public full text](https://europepmc.org/articles/PMC13820755), particularly Tables S3, S6 and S7. ECTOP-2002 randomized selected patients with middle or lower thoracic squamous cancer, no radiographic cervical involvement, and no neoadjuvant treatment. The findings below do not extend to modern neoadjuvant therapy, a different population, or a different assay of lymph nodes.

## Why the aggregate data are enough to bound the diagnostic comparison

The two published chest-positive margins sum to 142, and 61 of 400 patients had the combined endpoint. The rounded unadjusted odds ratio of 3.73 implies 38 chest-positive patients among those 61; no other integer table matches the reported two-decimal ratio under the complete published margins. The resulting Wald interval reproduces the supplement. For abdominal positivity, the corresponding count is 26 of 61. We do **not** invert the adjusted model.

The 61 combined endpoint cases consist of 43 positive neck pathology cases and 18 additional patients identified by recurrence alone. In the three-field arm, 7 of the 43 had no thoracic or abdominal node involvement. Therefore, at least 38 minus 18 = 20 of the pathology cases had positive chest nodes, and at most 43 minus 7 = 36 did. These elementary bounds do not require a model of recurrence or assumptions about how postoperative risk changes.

We enumerated integer tables satisfying the joint regional and composite margins, including the pathology-negative recurrence cases in each arm, and retained witnesses at both extremes. A separate mixed-integer program gives the same extrema.

| Marker measured on surgical pathology | Positive predictive value for neck pathology | Sensitivity | Neck pathology if marker negative |
|---|---:|---:|---:|
| Thoracic nodes positive | 29.0%–52.2% | 46.5%–83.7% | 5.3%–17.6% |
| Abdominal nodes positive | 12.9%–41.9% | 18.6%–60.5% | 12.3%–25.4% |

The corresponding **unadjusted** thoracic pathology odds ratio is bounded by 1.92–19.32, whereas the abdominal range, 0.44–5.14, allows the opposite direction from the positive unadjusted result on the combined endpoint. The published adjusted odds ratio of 3.55 for thoracic positivity concerns the combined endpoint, not any of the diagnostic performance measures above.

These bounds cannot establish preoperative or intraoperative diagnostic performance, the benefits of selecting patients for additional surgery, or validated clinical thresholds. Positive chest and abdominal status here refer to final surgical pathology.

## A separate bound on the proposed salvage pathway

The article notes that all eight two-field patients with isolated cervical recurrence received salvage treatment. If a hypothetical no-salvage policy affects only those same eight people, with no change to earlier care, detection, or recurrence, the absolute effect on any fixed-horizon binary survival risk in the 200-patient arm is at most **4 percentage points**. That is a ceiling, not a benefit estimate. There is no untreated control among these eight, and the reported median post-recurrence survival does not identify how many lives were extended by salvage. This bound is not a recalculation of the published Kaplan–Meier curve and does not assume lost-to-follow-up patients survived.

## Reproduction

Run `python bounds.py` and, with NumPy and SciPy installed, `python independent_lp.py`. The inputs, label choices and endpoint witnesses are in the code and output files. We redistribute no patient-level data or source PDFs. This is an independent, AI-assisted aggregate reanalysis, not externally peer reviewed and not medical guidance.
