# How far does the seafloor carbon map generalize?

**Reproducibility note, 10 December 2026. Not peer reviewed.** Near an existing measurement, a model may be able to label a new sample without learning relationships that travel to a different margin. In two independent grid placements, imposing a geographic gap between training samples and held-out samples substantially reduced the scores of simple public-data baselines. The comparison does **not** recompute the paper's scores, and it does not refute the regional carbon patterns.

## Three checks against the public record

1. **The reported count implies about 1%, not 0.01%.** Supplementary Figure 17c (PDF p. 19) prints 129 sites with below-50% stability during random deletion tests, and labels that as 0.01%. Figure 2's workbook contains 13,634 sample locations, 13,096 with a hotspot class. The fraction is therefore 0.946% of all workbook locations or 0.985% of the classified locations. We counted the rows both through the workbook API and directly in the worksheet XML. This corrects the scale of the reported exceptional fraction, not the paper's reported count or the broad observation that most labels were stable under random deletion. We did not rerun the 1,000 deletion experiments.
2. **A tile width is not a distance between train and test points.** A point on one side of a tile boundary can be arbitrarily close to a point on the other. The public classifier script uses a spherical equidistant-cylindrical projection with a 60° standard parallel. For actual source-workbook rows 11083 and 11084, separation is 407.865 km in those projected coordinates but only 139.295 km along the sphere; this pair does not cross the map seam. This is a check of coordinate meaning, **not** a claim that these rows were used across one of the authors' split boundaries. The cited archive contains the call to its spatial splitter but not the imported `ml_utils.py` implementation or individual fold membership, so we cannot establish what separation the published analysis enforced.
3. **The archived Figure 6 preprocessing needs clarification.** The cited subclass script computes a filtered array, but fits its clustering model to the unfiltered array, after replacing missing cells (including those outside the class of interest) by −9999. At least in the simple case of a mixture of completely masked rows and fully normalized rows, a globally optimal two-cluster solution uses one cluster just for the masked rows. A cluster containing one of each row type would contribute at least 7 × 9999² / 2 to squared error, more than the entire upper bound of 4320 × 1948 × 7 / 4 obtained by putting all valid rows at the midpoint and masked rows at their common value. Real rasters can have partly missing features, MiniBatchKMeans is approximate, and we do not have the original feature rasters or final Figure 6 plotting inputs. This flags the **archived code path**, not demonstrated failure of the published Figure 6 result. The publication also describes choosing the minimum raw inertia over k=2…9; the mathematical minimum of k-means cannot increase with k, and the archived script writes every candidate's inertia rather than specifying an elbow or other selection rule.

## Same held-out points, with and without a geographic gap

We used the 13,096 Figure 4 rows linked to Figure 2 by ID, position and class. We held out groups of projected 400-km square tiles in six folds. For each grid placement, exactly the same test points were scored three times, excluding training rows within 0, 200, or 400 true spherical km of any test row. The two grid placements differ by 200 km along both axes and are sensitivity checks on the **same** observations, not independent geographic replications. The gap is checked with both a three-dimensional chord-distance tree and a separate haversine tree.

Weighted F1 (1 is best; ranges span the two placements):

| Predictor | No gap | 200-km gap | 400-km gap |
|---|---:|---:|---:|
| Nearest training location's label | 0.887–0.899 | 0.750–0.809 | 0.636–0.669 |
| Forest using only location | 0.848–0.857 | 0.692–0.743 | 0.474–0.581 |
| Forest using the six Figure 4 measurements | 0.766–0.782 | 0.681–0.689 | 0.526–0.608 |

The environmental baseline loses about 17–24 F1 points at 400 km, and the location-only baselines also lose substantial score. A plain nearest-location label already scored about 0.89 without the gap. The 400-km gap also reduces the amount and changes the distribution of training data. These comparisons measure sensitivity to an intentionally harder task; they do not isolate the effect of cross-boundary leakage, estimate the paper's random-forest accuracy, or show that environmental conditions are unimportant. They use six available Figure 4 variables, **not** the paper's seven final predictor layers. The target classes were constructed in advance by the authors from geographically smoothed observations; we did not recompute training and test labels separately from unsmoothed carbon measurements. Resolving whether the final model transfers to genuinely unmeasured margins requires fold assignments, the split helper and processed predictors, and a geographically isolated validation using independent targets.

## Replay

The experiment uses data distributed with [Paradis et al., Nature Communications](https://doi.org/10.1038/s41467-026-80030-9): [source workbook](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-80030-9/MediaObjects/41467_2026_80030_MOESM3_ESM.xlsx), [supplement](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-80030-9/MediaObjects/41467_2026_80030_MOESM1_ESM.pdf), and [versioned author code](https://doi.org/10.5281/zenodo.17804622). This note links to the source materials rather than redistributing them. The workbook SHA-256 ending in `444fd` is pinned in the verifier; the cited early edition may later be replaced.

Use Python 3.12 with NumPy 2.3.5, SciPy 1.17.0, scikit-learn 1.8.0, and openpyxl 3.1.5. Download the publisher workbook and run:

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python verify.py path/to/source.xlsx
```

The source scripts inspected were `05_ML_hotspots_OC.py`, `07_new_classification_clustering_subclasses.py`, and `constants.py`. The spatial test is inspired by the general distinction between interpolation and transfer discussed by [Meyer and Pebesma (2021)](https://doi.org/10.1111/2041-210X.13650). The calculations and draft were prepared with AI assistance, checked against the primary materials, and have not been externally reviewed.
