# A radial BAO consistency check for a backreaction model

**Result.** The radial-ruler convention used in a December 2026 preprint does not recover the standard radial BAO observable in its open-FLRW limit. Holding the published compressed BAO likelihood fixed, another convention that does recover that limit sharply worsens the fits of both curvature templates, even though their inferred matter density moves closer to the low-redshift comparison.

This is a reproducible sensitivity result, not a new fit to the underlying galaxy catalogs, a diagnosis of the true BAO ruler in an inhomogeneous universe, or a verdict on backreaction in general.

## The exact limit

Davari and Appleby’s [preprint §II.2 and §II.3](https://arxiv.org/html/2612.05125v1#S2.SS2) uses a radial metric element at fixed cosmic time of

```
dℓ = a L |dr| / sqrt(1 − κr²),    L = c/H₀.
```

Their angular model assigns the ruler proper length a r_d. They explicitly use the coordinate interval L|dr| as the radial comoving ruler in Equations 40–41, rather than the radial metric distance. If the same local proper length a r_d is assigned in the radial direction, that gives r_d = L|dr|/sqrt(1 − κr²). At first order in the ruler separation, the resulting radial distance is their Eq. 41 divided by sqrt(1 − κr²). We do not change the geodesic, transverse relation, expansion law, or likelihood.

At n = −2 the curvature-matched metric (II) is open FLRW, so κ is constant and 1+z = 1/a. The proper-ruler relation then gives the standard D_H=c/H, while the coordinate-ruler relation gives D_H=(c/H)sqrt(1−κr²). The two agree in the flat limit or at the origin but not generally in open FLRW. For illustrative Ω_m=0.3 and z=2.33 in this limit, the coordinate prediction is 43.0% higher. That percentage is a limiting-case demonstration, not a measurement or the best-fit correction.

## Fit to the same compressed observations

| Geometry | Coordinate-ruler Ω_m | Proper-ruler Ω_m | Coordinate-ruler minimum χ² | Proper-ruler minimum χ² |
|---|---:|---:|---:|---:|
| I, curvature normalization fixed | 0.564 | 0.409 | 5.95 | 52.53 |
| II, curvature normalization matched | 0.470 | 0.396 | 6.32 | 36.65 |

The flat ΛCDM comparison gives Ω_m=0.2975 and minimum χ²=10.27. The source paper’s Table 6 gives approximately 0.565, 0.470 and 0.298 respectively for the coordinate-ruler comparisons. Our minima with the public archived likelihood are smaller by about 0.21–0.27 in χ², so this is a close reconstruction, not a byte-for-byte reproduction. The shift under the proper ruler is over 30 units of χ² in either template. The matter-density shifts take the fits closer to the paper’s principal lower-redshift fits (0.383 and 0.366), but the fits to BAO themselves become much worse. Those are distinct diagnostics.

The conditional χ² penalty survives dropping either high-redshift Lyα bin pair (+26.09 for I, +19.08 for II) or the z=0.706 LRG pair (+47.38, +31.26). The comparison refits all three parameters within each reduced sample.

The preprint already notes that the radial ruler identification is an assumption and that the published DESI distance compression was calibrated using a fiducial FLRW geometry. This check isolates the open-limit inconsistency and quantifies its consequences within that same conditional likelihood. It does not replace a forward-model test of galaxy clustering with an anisotropic, evolving ruler.

## Replay

Use Python 3 with NumPy and SciPy. Download the two [pinned public inputs](https://github.com/CobayaSampler/bao_data/tree/bb0c1c9009dc76d1391300e169e8df38fd1096db/desi_bao_dr2) with `bash fetch-inputs.sh`, then run:

```sh
python fit.py
python replay.py
python sensitivity.py
```

`fit.py` integrates in observed redshift and profiles out the ruler scale analytically. `replay.py` independently integrates in scale factor, inverts the redshift numerically, and fits the ruler scale directly. Their endpoint minima agree within 0.000001 in χ².
