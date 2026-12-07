# A North Atlantic depth interval changes the glacial carbon budget

[Iwasaki et al. (2026)](https://doi.org/10.1038/s41467-026-79497-3) estimate that deep-ocean storage increased by **66 ± 19 Gt of carbon** during the MIS 4 glacial drawdown, about **62%** of the roughly 106 Gt of carbon that left the atmosphere. In their [Supplementary Table 3](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-79497-3/MediaObjects/41467_2026_79497_MOESM1_ESM.pdf#page=11), one North Atlantic interval does not follow the midpoint rule in the Methods. Applying that rule while holding the authors' other inputs fixed gives **56.2 ± 18.9 Gt**, or about **53%** of the atmospheric loss. This is a reproducibility check on one volume calculation, not a new reconstruction.

## Where the difference comes from

The Methods put the boundary between adjacent cores halfway between their representative depths. At the shallow and deep edges, the interval is extended just far enough to place the end core at the midpoint of its assigned interval.

| North Atlantic input | Representative depth (m) | Published interval (m) | Interval from Methods (m) |
|---|---:|---:|---:|
| VM28-122 | 1,800 | 605–1,595 | 900–2,700 |
| MD95-2039 | 3,600 | 2,700–4,500 | 2,700–4,500 |

The published interval for VM28-122 does not contain its own representative depth, leaves a 1,105 m gap before the next interval, and duplicates the bounds used for South Pacific core U1542. Checking all four regions in Table 3 under the stated rule finds this is the only mismatching row. We use the depths selected in Table 3, not a fresh estimate of the physical core depths. A prior [North Atlantic proxy study](https://cp.copernicus.org/articles/21/1281/2025/) explains why 1,800 m is the effective representative depth for VM28-122 rather than the deeper retrieval depth.

This is not just a mislabeled row: Table 2's MIS 4 concentration change for VM28-122 (−51.92 micromoles per kilogram), multiplied by the published area and the **990 m** thickness, independently yields **−12.3362 GtC**, matching the published **−12.34 GtC**. The **1,800 m** thickness implied by the Methods instead yields **−22.4294 GtC** for that row. The regional Methods list also says “North Pacific” where Table 3 lists the two North Atlantic sites. We retain the table's regional assignments and area; no coordinate or basin-area correction is assumed.

## What changes if the stated rule is applied

| Transition | Printed increase (GtC) | Volume-only recalculation (GtC) |
|---|---:|---:|
| MIS 5e to 5d–5b | 25.12 ± 11.75 | 21.93 ± 12.03 |
| MIS 5a to MIS 4 | 66.26 ± 18.65 | 56.16 ± 18.86 |
| MIS 3 to MIS 2 | 52.95 ± 11.88 | 50.99 ± 12.00 |

The summed rounded entries reproduce the printed totals to 0.01 GtC. The recalculation changes only the VM28-122 thickness and its propagated concentration uncertainty; it uses the same root-sum-square combination for comparability. A separate calculation from Table 2's concentrations, the two interval thicknesses, and the reported totals agrees within 0.01 GtC. The quoted uncertainty does not add any allowance for correlated errors, poorly sampled regions, or other volume choices beyond the original calculation.

The revised arithmetic still supports a substantial modeled deep-ocean contribution. It does not determine the true fraction of the drawdown caused by ocean carbon storage or test the paper's circulation mechanism. If the authors used a different intended depth bin, a clarification would be needed before calling 56.2 GtC their corrected estimate.

## Replay

From this directory, run both scripts with Python 3.10+ and no third-party packages:

- `python3 replay.py`: checks the depth-interval rule for all rows and scales the one reported volume.
- `python3 check_from_dic.py`: independently converts the North Atlantic concentration change to carbon mass before applying the difference to the printed totals.

The inputs are a transcription of the numeric entries needed from Supplementary Tables 2 and 3. No source PDF or image is bundled. This check has not been externally peer reviewed.

Follow-up: [South Pacific core timing and archive coverage](timing/README.md).
