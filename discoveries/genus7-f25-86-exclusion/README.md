# No 86-point genus-seven curve over F25

**The maximum number of rational points on a smooth, projective, geometrically connected genus-seven curve over F25 lies between 84 and 85, inclusive.** This rules out 86, the previous upper bound of this project. The exact answer (84 or 85) remains open. [Howe's curve](https://manypoints.org/Details.aspx?g=7&q=25) supplies the lower bound. This is a computer-assisted, AI-assisted proof and has not been externally peer reviewed.

## Reduction to five systems

The [87-point exclusion](../genus7-f25-87-exclusion/) and its predecessors give the upper bound 86. For 86 points, the [Weil-type sieve](../genus7-f25-86-four-types/) and [type-B exclusion](../genus7-f25-86-type-b-exclusion/) leave only type A: the Jacobian is isogenous to `E^6 × E′`, with elliptic Frobenius traces −9 and −6. Here (E: y^2=x^3+3x+2) is defined over F5, and fifth-power Frobenius (w) satisfies (w^2-w+5=0).

The [previous determinant-seven exclusion](../genus7-f25-86-determinant-seven-exclusion/) leaves 51 marked lattice complements. In each, two maps to E have a Hermitian Gram determinant eight; the pair is birational onto its image, since degree (e>1) would require (e^2 | 8) and all Gram entries divisible by (e), and the census chooses a matrix not divisible by two. The image divisor on `E × E` has matrix adjugate to the Gram matrix and arithmetic genus nine. The selected pairs, after swapping factors or changing signs as needed, have diagonals and cross terms drawn from:
 
| Degrees | Cross term(s), up to sign | Marks before this test |
| --- | --- | ---: |
| 3, 3 | 1 | 2 |
| 4, 7 | (2w), (2w̄) | 37 |
| 7, 9 | (-5+3w), (-5+3w̄) | 12 |

The induced polarization on the product has kernel killed by eight. Because (#E(F25)=35), the polarization map is bijective on rational points of the product and its dual. Thus every rational line bundle of each numerical class is a rational translate of one displayed system.

Write (V=P^{-1}(0)), (H=Q^{-1}(0)) and (G_u={P=u(Q)}). For (c=1), the class is (2V+G_1+2H). For (c=2w), take (5V+G_{w-1}+G_{w+1}-8H). For (c=-5+3w), take (6V+G_{w-3}+G_{w-2}+G_w-16H); conjugate the endomorphisms for the other two possibilities. Add (G_{-u}) for each (G_u). The resulting envelopes have classes (4V+4H, 9V+16H, 12V+30H), respectively. In fact (G_{u}+G_{-u} is linearly equivalent to 2V+2deg(u)H) from (x(P)-x(u(Q))): every (u) here has odd degree, so the kernel sum is zero, counting inseparable multiplicity. Restrictions of the envelope to the companion graphs have degrees at most 8, 79, and 162. Two disjoint sets with more rational F625 points than those degrees give identical eight-dimensional kernels, hence exact section spaces over F25.

## Point and singularity restrictions

For a putative image (D), the normalization (C) has genus seven, so the total geometric delta invariant is two. The Frobenius traces imply
```text
#C(F625) = 626 − [6(81 − 50) + (36 − 50)] = 454.
```
Changing an image to its normalization changes either field's point count in absolute value by at most two: at a rational singularity with (r) geometric branches, the change lies between −1 and (r-1), each bounded in absolute value by its local delta, and a singularity not rational over that field contributes nothing. Therefore (#D(F25) in [84,88]) and (#D(F625) in [452,456]).

The exact search covers all three ways two geometric units of delta can occur:

1. **A conjugate pair.** If there is no rational singularity, there are two degree-two conjugate geometric singularities of delta one. We traverse all 176,400 nonrational conjugacy orbits on (E(F625)^2). Vanishing of the value and both first derivatives at one representative gives linear conditions over F625; coefficients are over F25, so separate the two F25 coordinates. This case needs exactly 86 F25 image points.
2. **Two rational singularities.** Impose the three singularity conditions at each of the 749,700 unordered distinct rational point pairs. In the (3,3,1) system the 41,650 pairs sharing a projection fiber can be omitted: two singularities have total intersection multiplicity at least four with that fiber, whose degree is three, so it would be a component.
3. **One rational singularity.** For delta two, its multiplicity is two and its tangent quadratic is degenerate. Test the 26 projective tangent directions at each of 1,225 rational points. Requiring the tangent quadratic to be a multiple of the square of the linear form vanishing on that direction gives two more linear conditions after singularity; a zero quadratic is included. A rational delta-two singularity has at most two geometric branches, since three branches already contribute at least three to delta. Thus only 85–87 F25 image points need testing here.

We evaluate a section in the envelope locally by taking the first coefficient after its compulsory vanishing on the companion graphs. The first-coordinate direction is transverse to every graph. For a companion through the point, its local leading factor is proportional to (X-λ Y), with (lambda) computed from the elliptic invariant differential. After the value and first derivatives vanish, the envelope coefficients of degrees (k+2), where (k) is the number of companions, give the quadratic of the true section by dividing this product of leading factors. The replay independently checks these equations at every rational point by taking univariate jets along six transverse directions and comparing on the singular-section kernel. Thus intersections of companions and points at infinity are included.

The calculations traverse the projective sections of every constrained kernel. Distinct traversals reverse the coefficient and constraint order in row reduction. The default passes use different extension-field point-counting arithmetic: direct finite-field evaluation and packed base-five digits. The optional FULL_SCALAR=1 pass also uses scalar base-field section evaluation and individual projective tests for exceptional dimension-four kernels, rather than the lookup-based incidence census. Repeated sections need only be checked once per class. A divisor with exactly the assumed total delta belongs to one singularity regime, so deduplication across regimes does not omit a true candidate. First we count F25 points, reject a forced fiber component or a rational singular count inconsistent with the regime, then count in F625. **No candidate in any of the five systems has both required point counts.** The extension count rules out candidates without guessing their detailed singularities or assuming all singularities are rational.

## Reproduce

Run `bash replay.sh` with Python 3, Bash and a C++20 compiler. It fetches and checks the pinned finite-field helper, constructs the section bases, and compares the separate traversals. AVX2 is optional. The preceding lattice and Weil-type reductions have their own linked replays. No peer review or independent external validation is claimed.
