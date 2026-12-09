# Three versions of the same El Niño forecast row

**Finding.** The published study's **6.5×** estimate is consistent with the saved notebook and the top-level table in its public archive, at a forecast peak relative Niño3.4 index (RONI) of **3.23 °C**. But a second copy of the table in the same archive uses **3.16 °C and 6.2×**, and the corresponding CSV on the authors' GitHub uses **3.41 °C and 7.6×**. Changing only the event threshold on the paper's fitted tails reproduces all three pairs of return periods to within 1%. That explains the discrepancy without requiring a changed climate model or a new tail fit.

| Source and location | Forecast RONI threshold | Pre-industrial return period | Current-climate return period | Printed probability ratio |
|---|---:|---:|---:|---:|
| Published Table 1, saved notebook, and Zenodo top-level CSV | 3.23 °C | 1,884 years | 289 years | 6.5 |
| Zenodo nested `data/EDT1_attribution.csv` | 3.16 °C | 1,497 years | 242 years | 6.2 |
| Authors' GitHub pinned `data/EDT1_attribution.csv` | 3.41 °C | 3,476 years | 460 years | 7.6 |

Sources: [Sengupta, Freund and King (2026), Table 1](https://doi.org/10.1088/1748-9326/aec3c1), [Zenodo archive v1.0](https://doi.org/10.5281/zenodo.23421524), and [the GitHub table at the inspected commit](https://github.com/adisen99/extreme_el_nino_2026/blob/ef76dd8ac1f2a4ebbee3aae530b3ec99e21a1c25/data/EDT1_attribution.csv). The 3.23 °C / 6.5× estimate is the one to cite as the journal result. We did not infer which forecast inputs generated the other thresholds, or treat them as verified observations.

## How much does the chosen peak matter?

The study fits generalized Pareto survival tails to pooled annual maxima in each climate, using a common shape and separate scales and thresholds. Holding that fit fixed, the reported individual forecast-member range of **2.55–3.73 °C** maps to central probability ratios of about **4.16×–10.17×**, with about **6.52×** at 3.23 °C. The direction is unchanged across those thresholds on the reconstructed curves, but the ratio and the return periods are sensitive to the chosen amplitude. At 3.73 °C the fitted exceedance probability corresponds to fewer than one expected exceedance in either fitted sample of model-years. That is an extrapolation diagnostic, not a count of observed model events.

This is *forecast-threshold sensitivity*, not the paper's confidence interval for model uncertainty. It does not combine the forecast distribution with the model bootstrap, privately recover forecast member data, or establish the actual 2026/27 peak. The attribution model compares the chances of exceeding a fixed amplitude in the two climates, rather than the probability that this forecast will verify.

## Method

Use the reported shape −0.087, scales 0.493 and 0.547 °C, and exceedance fractions 1182/7875 and 133/885. Invert the fitted survival law from the journal's 1,884- and 289-year return periods at 3.23 °C. The inferred fitting thresholds, about 1.031 and 1.471 °C, agree with the rounded notebook values. Then change the event threshold, not the fitting thresholds, and cross-check return periods with the direct anchored survival-ratio identity. The check uses rounded published parameters, so it is not expected to duplicate every displayed digit or bootstrap interval. As a separate consistency check, averaging the two replacement orders yields about 68% of the fitted excess relative risk at 3.23 °C from the location shift, consistent with the paper's approximate two-thirds statement. This decomposition is descriptive, not an independent causal partition.

## Replay

```sh
curl -fLsS 'https://zenodo.org/api/records/23421524/files/adisen99/extreme_el_nino_2026-1.0.zip/content' -o archive.zip
curl -fLsS 'https://raw.githubusercontent.com/adisen99/extreme_el_nino_2026/ef76dd8ac1f2a4ebbee3aae530b3ec99e21a1c25/data/EDT1_attribution.csv' -o table.csv
python3 replay.py archive.zip table.csv > replayed.txt
diff -u results.txt replayed.txt
```

The script checks input hashes and uses only the Python standard library. It verifies the published file discrepancies and conditional calculation; it does not rerun the original model fits.
