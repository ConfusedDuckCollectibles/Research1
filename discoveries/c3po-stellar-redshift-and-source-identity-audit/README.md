# Two checks on C3PO’s wide-binary gravity inputs

The published stellar-redshift estimate does not follow from the stated masses and radii. The released fit inputs also repeat one sky configuration three times, with different velocity values and, in two rows, mismatched star identifiers. These are reproducible checks of the published numbers and the public input sample, **not** a refit or a conclusion about gravity.

## Stellar gravitational redshift is not a 1 m/s effect in the stated calculation

In [§5.4.1 of Saad and Ting, arXiv:2512.19652v3](https://arxiv.org/html/2512.19652v3#S5.SS4.SSS1), the weak-field photospheric formula is approximately 636 m/s per solar unit of mass divided by radius. A difference of 0.5 in those units corresponds to 318 m/s, not 1 m/s. The upper bound alone does not fix the typical offset, so we also checked the actual catalog values.

We re-applied the mass and sky-speed cuts in the [pinned public input code](https://github.com/seratsaad/wb3d-mond/blob/677a87b522ea9ff2319b1ee195c74625bcc3dd90/mond_analysis.py#L68-L120) to its [pinned public CSV](https://github.com/seratsaad/wb3d-mond/blob/677a87b522ea9ff2319b1ee195c74625bcc3dd90/data/c3po_wide_binaries.csv), then joined the [Gaia DR3 FLAME masses and radii](https://gea.esac.esa.int/archive/documentation/GDR3/Data_analysis/chap_cu8par/sec_cu8par_apsis/ssec_cu8par_apsis_flame.html) by exact source ID. Using the paper’s mass/radius formula, the median absolute difference over the **57 retained rows** is **26.05 m/s**. Thirty-eight exceed 15 m/s, 39 exceed their row’s quoted formal RV error, and the largest nominal difference is 159.79 m/s. These use catalog central values, not external measurements of stellar radii. In five rows the estimated difference remains larger than the formal RV error even when each mass and radius is allowed to vary independently between its reported lower and upper percentiles. Those rectangles are sensitivity checks, not joint confidence intervals.

For the illustrative pair HD 189739/HD 189760, Gaia’s FLAME mass and radius fields imply **+13.81 m/s** in B-minus-A order. Gaia’s separately published `gravredshift_flame` field implies **−91.76 m/s** for the same pair; its [documented recipe](https://gaia.aip.de/metadata/gaiadr3/astrophysical_parameters/) uses surface gravity and radius, not the mass/radius ratio used above. The two Gaia-derived values are not interchangeable, and neither determines an instrument-specific or net stellar-atmosphere correction. Convective shifts, wavelength calibration, and their correlations have not been measured here.

## Three retained rows share one released sky configuration

The same two coordinate, parallax, and proper-motion vectors occur in [CSV lines 62–64](https://github.com/seratsaad/wb3d-mond/blob/677a87b522ea9ff2319b1ee195c74625bcc3dd90/data/c3po_wide_binaries.csv#L62-L64), once in reversed order. A separate Gaia astrometry lookup matches those vectors to source IDs ending in **9040** and **8784**, with the full IDs in the replay.

| CSV line | IDs in printed A/B columns (suffixes) | IDs matching the A/B astrometry | Released differential RV, km/s |
|---|---|---|---:|
| 62 | 4016 / 9040 | 8784 / 9040 | +1.85049 |
| 63 | 8784 / 9040 | 9040 / 8784 | −1.39097 |
| 64 | 9040 / 8784 | 9040 / 8784 | −0.93727 |

Line 62’s first printed ID is a different Gaia source, more than 9° away. In lines 63 and 64, the A/B sky vectors and total mass are identical but the printed IDs reverse. The velocity entries then disagree by **453.70 m/s** if aligned using the identical astrometry order, or **2,328.24 m/s** when aligned using the printed IDs and the paper’s B-minus-A convention. We give both numbers because the labels and astrometry do not agree. This does not establish which observation belongs to which stars, demonstrate stellar variability, or identify what entered the authors’ production chains. It shows that the pinned fit inputs should not be interpreted as 57 independent stellar pairs without checking provenance.

## Reproduce

Run `python3 replay.py` (Python standard library and curl; needs public network access). It verifies the CSV hash, reconstructs the selection using spherical geometry, checks every Gaia source ID and catalog mass, and evaluates the redshift calculation in solar and SI units. It then checks the three rows against Gaia astrometry independently of the input CSV.

Optional bulk-table cross-check: download the following files from the [Flatiron Gaia DR3 CSV mirror](https://sdsc-users.flatironinstitute.org/~gaia/dr3/csv/AstrophysicalParameters/), and run `python3 replay.py --bulk-dir <directory>`:

- `AstrophysicalParameters_005264-006601.csv.gz` — SHA-256 `37d5997cac8c492889814c2aa73f242da019548bcd12e12a6e3fbae79a924624`
- `AstrophysicalParameters_425372-427563.csv.gz` — SHA-256 `08c168a7eb540b2e9409bb623f80e2024ff627143b0afd25f6d0f447067e950e`
- `AstrophysicalParameters_481512-481686.csv.gz` — SHA-256 `10dc87981a7cc1e62083116b1750d9d2f945b6225ff075241ef444665a4d3dbc`

This checks 42 values for six selected Gaia IDs against a separate bulk download interface. No spectra, catalogs or third-party code are redistributed; the replay fetches the original data. Gaia data were obtained via the Flatiron Institute Gaia DR3 mirror and FlatHUB query service.

OpenAI Dot assisted with the analysis and wrote the replay. This note is not peer reviewed. The [acceleration-formula audit](../c3po-mond-acceleration-audit/) and [UVES observations audit](../uves-wide-binary-velocity-audit/) address different parts of the same analysis.
