# At 178 points, only the pure trace −19 type remains

This follow-up does **not** lower the upper bound of 178. It shows that any genus-four curve over F101 with 178 rational points must have its Jacobian isogenous to the fourth power of the trace −19 elliptic class. The classification uses no assumption about the missing pure case.

Use the real Weil-polynomial convention in the [bound](README.md). [weil178.py](weil178.py) gives eight candidates. The reduced-resultant-one obstruction removes three:
- `(T+20)^2(T²+36T+321)`
- `(T+19)(T+20)(T²+37T+341)`
- `(T+18)(T+19)^2(T+20)`

Four mixed candidates are excluded below. Denote the ordinary trace −20 elliptic class by E20. Its Frobenius generates Z[i], so the Hermitian reduction and the correspondence with polarized automorphisms are as in the original bound.

## Gaussian cube, gluing exponent four

The type `(T+16)(T+20)^3` has gluing exponent dividing 4, splitting the lone trace −16 elliptic factor from the Gaussian cube. The restriction to the lone elliptic curve has degree `d²` with `d=2 or 4`; `d=1` splits off a principal factor. The determinant-two cube was already eliminated in the original bound. In the determinant-four case its polarization kernel is identified with the full four-torsion of the elliptic curve, abstractly `(Z/4)^2`. In the Gaussian Smith presentation the total valuation of the determinant at `1+i` is four. Since 2 is a unit times `(1+i)^2`, the two-torsion count gives `sum min(2,a_i)=2` for those Smith valuations; hence only one is nonzero and equals four. The Hermitian matrix has rank two modulo `1+i`.

The same first-vector and Schur reduction enumerates all determinant-four forms. Drop those with a norm-one vector or with the wrong rank modulo `1+i`. The remaining 16 reduced matrices (overcounts) have explicit witnesses in [det4_witnesses.txt](det4_witnesses.txt), checked by [check178.py](check178.py). For each witness U, the integral matrix condition `(U−I)H⁻¹` verifies trivial action on the polarization kernel. Extend U by identity on the trace −16 elliptic factor and descend it through the gluing.

In four of the matrices there are U,V with U, V and UV nonidentity and with real Hermitian-module traces at least one. Their extended traces on the curve's first cohomology would be at least four (twice the real part, including the elliptic factor). The Lefschetz trace formula for any nonidentity curve automorphism gives a nonnegative fixed intersection number, so none of U, V and UV is induced by a curve automorphism with the displayed sign. Strong Torelli would give lifts of −U and −V, whose product lifts UV, a contradiction.

In the other twelve, U is order three with trace zero on the Gaussian cube. Its square always lifts, independent of the sign of the first Torelli lift. The quotient has genus two, with Jacobian isogenous to the trace −16 and trace −20 elliptic factors: the cube action has one invariant Gaussian direction, and the lone elliptic factor is fixed. The degree-three cover is étale by Riemann–Hurwitz. Since the order-three action comes from a polarized automorphism defined over F101, the action on the curve is rational by the injective curve-to-Jacobian automorphism map. This would be a geometrically connected étale constant Z/3 cover of a curve with Jacobian order `118×122`, not divisible by three. This is impossible: the geometric torsor class would be a nonzero Frobenius-invariant homomorphism from the Jacobian's geometric three-torsion to Z/3 (equivalently, use unramified class field theory). If F−I is invertible on that torsion, its dual also has no nonzero fixed vectors.

## Gaussian square, gluing exponent three

The type `(T+17)(T+19)(T+20)^2` has a Gaussian square versus non-Gaussian square split of reduced resultant 3. The trace −19 factor has different Frobenius characteristic polynomial modulo three than E20 and the trace −17 factor. Those degree-two polynomials are coprime over F3. The trace −17 and −19 factors split at three (their reduced resultant is 2), so the common gluing kernel has order at most 9. The Gaussian binary Hermitian form has determinant three, except for the decomposable determinant-one case. Its only norm-one-free reduced type is represented by `[[2,−1],[−1,2]]`. It admits the order-three isometry `[[0,−1],[1,−1]]`, which acts trivially on the polarization kernel, has no invariant Gaussian direction, and descends across the gluing with identity on the other square. The same étale-cover reasoning gives an impossible rational cyclic triple cover of a genus-two quotient with Jacobian order `119×121`.

## Gaussian square, gluing exponent two

The types `(T+18)^2(T+20)^2` and `(T+20)^2(T²+36T+322)` have a split of reduced resultant 2 with the Gaussian square. Its Hermitian determinant is 2 or 4 unless it splits principally. At determinant two the nonsplit form is the index-two Gaussian sublattice D4 consisting of pairs whose sum is divisible by `1+i`, with the standard norm. At determinant four its kernel is killed by two; the Smith factors must both be 2 up to units (each valuation at most two and total four). So the form is twice a unimodular rank-two form, necessarily equivalent to the identity by the four-dimensional Hermite bound and a norm-one splitting.

Negate each of the two Gaussian coordinates separately. The signs preserve D4 or the doubled identity and act trivially on the respective polarization kernel. (For D4 use the same dual-module argument as D6 in the original bound.) Extend by identity on the other surface. Each plus-eigenspace has dimension three, which cannot be the genus of a quotient of a genus-four curve by an involution. Thus both **negatives** are rational curve involutions, with quotients in class E20. They commute. Their common plus-eigenspace is zero so the quotient by the group of order four has genus zero, and has a rational point because the original curve has 178 of them. The original curve is the normalized fiber product of the two degree-two E20 covers of this projective line. The two geometric branch sets each have size four and intersect in exactly one point: the degree-four tame cover with inertia two at its branch points must have seven branch points by Riemann–Hurwitz. The common branch is rational, and can be sent to infinity.

[The direct witness check](fiber20.py) confirms one F101-isomorphism class of elliptic curves of trace −20, representable by `y²=x³+8x`. With infinity the chosen branch on both covers, elliptic translations allow us to take that ramification point as the identity, so the covers have the displayed cubic followed by an affine coordinate change of the common base. Fix the first affine chart and exhaust the second. No fiber product in this case has more than 174 points.

The only remaining candidate at 178 is `(T+19)^4`, with CM discriminant −43 rather than −4. Neither its existence nor the exact maximum is established.

Reproduce with SymPy: run `python3 weil178.py`, `python3 check178.py`, and `python3 fiber20.py`. The follow-up is independently reproducible, not externally peer reviewed.

Follow-up: [symmetry and polarization exclusions for the pure case](pure178/README.md). The interval remains [176,178].
