# Euclid’s five-arcsecond veto can miss a known candidate inside the cutout

**Finding.** Apply the new faint-lens search’s five-arcsecond exclusion rule to the recorded original cutout centres of the **15,072 known grade-A/B ECLIPSE candidates**. The rule would keep **24** centres despite each being associated with an ECLIPSE candidate. In **23** cases, the catalogue centre of the known system sits inside a nominal 20.1-arcsecond square cutout, irrespective of the square’s orientation. This demonstrates a real positional failure mode, not 23 established overlaps with the new 4,432-object catalogue.

Sources: [Li et al., December 7, 2026 preprint, §§IV.1–IV.3](https://arxiv.org/html/2612.10219v1#S4); [Lines et al., ECLIPSE object catalogue and column documentation, Zenodo 19654904](https://doi.org/10.5281/zenodo.19654904).

## Test the actual centre rule against known examples

The new search excluded cutouts whose centres were within five arcseconds of an ECLIPSE grade-A or grade-B system. That is a test of the **cutout centre**, not of all objects visible in the cutout. We decode the observed search position from ECLIPSE’s archived `id_str_for_cutout`, then compare each with **all** known grade-A/B catalogue positions. Where the archive already gives an offset (15,046 of the 15,072 rows), the decoded distance agrees at its published rounding precision. For every exception, we independently confirm the nearest match with spherical haversine distances to every reference centre.

The 23 inside the conservative ten-arcsecond inscribed radius comprise **13 grade A and 10 grade B**; 12 have ECLIPSE’s large-system flag. The largest inside offset is 9.973113 arcseconds. The one additional case has a 12.309038-arcsecond offset, so the nominal square’s orientation would matter. The IDs and offsets are in [examples.csv](examples.csv), derived from the cited CC BY 4.0 ECLIPSE release. “Inside” refers to the system centre, not necessarily all of its arcs or images.

These cutouts are a stress-test sample from the **earlier** catalogue. They may not be among the model-selected inputs for Li et al. The new catalogue download pointed to a sign-in page in our access check, so we did not intersect the 4,432 rows or assign a duplicate rate to them. Neither a five- nor ten-arcsecond centre match alone establishes physical identity. Comparing candidate-centred footprints or reviewing overlapping images would test that claim more directly.

## Two printed comparisons survive conservative stress tests

- **Fainter cuts returned fewer candidates per inspected cutout.** Even putting all 239 duplicate removals back into whichever one brightness interval most favors a reversal, the possible pre-dedup shortlist yields are **20.58–23.24%**, **8.43–9.73%**, and **5.32–6.55%**, from bright to faint. The order cannot reverse due to that bookkeeping alone. These yields are not lens purity or survey completeness.
- **Missing photo-z estimates alone cannot erase the difference at redshift 1.** Assigning each unmeasured estimate either above or below 1 gives **52.35–61.12%** above 1 in the new probable sample and **14.00–23.81%** in ECLIPSE grade A. The narrowest gap is **28.54 percentage points**. These are photometric redshift estimates for catalogue detections, not a spectroscopic census of foreground lenses: blended source light and the different selection methods are outside the missingness calculation.

Run with Python 3, NumPy and SciPy:

```sh
curl -fL 'https://zenodo.org/records/19654904/files/ECLIPSE_object_catalogue.zip?download=1' -o ECLIPSE_object_catalogue.zip
python3 audit.py ECLIPSE_object_catalogue.zip regenerated.csv > regenerated.txt
diff -u examples.csv regenerated.csv
diff -u results.txt regenerated.txt
```
