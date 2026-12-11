# Reducing one 86-point genus-seven case to two divisor classes

**Result.** If the remaining type-(B) candidate for an 86-point genus-seven curve over F₂₅ exists, it embeds as a smooth curve in the product of two maximal elliptic curves. In the quaternion marking used below its image lies in one of **two explicit numerical divisor classes**. This reduces one open case to at most 72 linear systems, up to rational translation. It does not prove that any of those systems contains an 86-point curve, and does not address the other 86-point type or the 85-point problem.

The earlier [86-point classification](../genus7-f25-86-four-types/) leaves the shifted real Weil types ((x-4)(x-1)^6) and (x^4(x^3-10x^2+29x-25)). We use only the second, called type (B). The [ramified lattice reduction](../genus7-f25-86-cubic-cover/) embeds the polarized maximal fourfold's Hermitian module as the inverse image of a nondegenerate hyperplane in a principal maximal module. Its exact sieve left 72 hyperplanes in principal class 6 and 216 in class 7. All numbering here is zero-based and uses the [previous principal lattice representatives](../genus7-f25-88-exclusion/).

## Two classes instead of 288 labels

Use the maximal elliptic curve (E) over F₂₅, with Frobenius (-5). Its endomorphisms are all rational over F₂₅. In the earlier quaternion basis write (w^2+w+1=0), (j^2=-5), `jw=conj(w)j`, and (s=(1+2w)(1+j)/3). The maximal order is generated as a lattice by (1,w,wj,s). Reduced trace is twice the real part.

An exact frame enumeration recovers the automorphism groups of the two principal modules and their full projective action on the hyperplanes over F₂₅. Each surviving set forms a single orbit:

| Principal class | Principal isometry group order | Surviving hyperplanes | Orbit size | Stabilizer order | Cross term (c) |
|---|---:|---:|---:|---:|---|
| 6 | 720 | 72 | 72 | 10 | (s-1) |
| 7 | 1,296 | 216 | 216 | 6 | (w-1) |

There are therefore at most two polarized maximal-fourfold isometry classes among the 288 surviving labels. This is not a count of curves or Jacobians. Independently of orbit compression, the replay checks **every** surviving hyperplane for an ordered pair of norm-three vectors with the claimed cross term (60 pairs per hyperplane for class 6 and 72 for class 7). Their cross trace tuples against (1,w,wj,s) are ((-2,0,-5,-4)) and ((-3,0,0,-1)); direct quaternion arithmetic checks both the tuples and reduced norm three.

## Why this gives a smooth divisor

Choose a rational point of the hypothetical curve as origin for its Jacobian map. The two vectors give two degree-three maps to (E). In the product their Hermitian degree matrix is `[[3,c],[conj(c),3]]`, of determinant (9-3=6). The maps cannot both factor through the same degree-three quotient: both induced maps would then have degree one, giving a dependent pair. Since the generic degree to their image divides three, the map to the image is birational.

For a birational pair, the image divisor's polarization matrix is the adjugate of the degree matrix, as in the [previous lattice argument](../genus7-f25-86-four-types/). Its arithmetic genus is (1+6=7) by adjunction. Its normalization already has genus seven, so the image is nonsingular and the map identifies it with the original curve. This deduction uses that the curve is geometrically connected and smooth, as in the underlying genus-seven problem.

Writing ((x,y)) for points of (E^2), and up to swapping the factors to fix the off-diagonal convention, the resulting numerical classes are represented by these sums of elliptic curves:

- Class 6: ((x=0)+(x+y=0)+(x-s(y)=0)).
- Class 7: ((x=0)+(y=0)+(x+y=0)+(x-w(y)=0)).

Indeed each summand contributes the rank-one Hermitian matrix of the indicated map to (E). Summing gives diagonal 3, off-diagonal (1-s) or (1-w), since (mathrm{N}(s)=2) and (mathrm{N}(w)=1). The actual smooth curve may be the zero set of a section of a line bundle in the class, not this reducible representative.

For either reference line bundle the polarization has determinant six and degree (36). Its kernel is killed by six, since the matrix has an integral adjugate. Frobenius is (-5) on (E^2), hence fixes all six-torsion. Therefore the map from rational translations to rational (operatorname{Pic}^0) twists has cokernel of size 36, giving at most 36 twist classes for each numerical class after translation. The ample line bundles each have six sections by Riemann–Roch and vanishing for ample line bundles on abelian varieties. What remains is an explicit finite-field section-evaluation problem; this note does not count their rational points.

## Replay

From a checkout of Research1, run `bash replay.sh` in this directory with GCC C++20 and Python 3. It consumes the published principal lattice data and the previous ramified census. It checks exact lattice isometries and orbit membership, separately locates the two-map witness in each hyperplane, and verifies the quaternion traces by direct arithmetic. The original ramified census is independently replayable in its own directory. No software downloads are required for the replay beyond using the repository sources. Prepared with AI assistance; not externally peer reviewed.
