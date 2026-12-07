# A bound for genus-four curves over the field with 101 elements

**A smooth genus-four curve over F101 can have 176 rational points, but cannot have 179 or more.** The [177-point exclusion](mixed177/) leaves only **176 or 178** for the exact maximum. The surviving 178-point case remains open. The Hasse–Weil–Serre bound is 182; the [manYPoints entry](https://manypoints.org/Details.aspx?g=4&q=101) showed no bounds when checked. That database gap is not a claim of priority.

The key step is reusable: a Jacobian of a genus-four curve cannot split up to isogeny as a principally polarizable gluing of a trace-distinct elliptic curve and the cube of a Gaussian ordinary elliptic class, when the gluing exponent is two or three and Frobenius generates the full Gaussian order. In the only nonsplit determinant-two lattice, three sign changes force incompatible involutions of the curve. Determinant three always has a norm-one vector.

A [follow-up classification](CANDIDATE178.md) shows that only the pure trace −19 isogeny type could attain 178.

## Proof

Write `T` for a real Weil-polynomial variable. At 182 points the only candidate is `(T+20)^4`. At 181 it is `(T+19)(T+20)^3`. At 180 the candidates are `(T+18)(T+20)^3` and `(T+19)^2(T+20)^2`. Of the four candidates at 179, three have a reduced-resultant-one split and the remaining candidate is `(T+17)(T+20)^3`. [weil.py](weil.py) enumerates them with exact rational root isolation: shift roots by 21 so they are positive, use their fixed sum and Maclaurin bounds on the other elementary symmetric sums, and keep only roots in the Weil interval. A reduced-resultant-one split forces a product with its product polarization, by [Howe–Lauter](https://arxiv.org/abs/1202.6308). A Jacobian of a smooth geometrically connected curve does not split as a principally polarized product.

### The pure Gaussian case

For the `(T+20)^4` case let `F` be the 101-power Frobenius and `V` its Verschiebung. The isogeny class is ordinary and the semisimple Frobenius satisfies `F²+20F+101=0` and `F+V=−20`. The integral endomorphism `F+10` squares to `−1`; its Rosati product with `V+10` is 1. Hence it is a polarized automorphism. The derivative of `F` is zero, so `F+10` acts by a scalar on differentials. Strong Torelli would give a curve automorphism inducing this action up to sign. It would act trivially on the canonical image: for a nonhyperelliptic curve the canonical map is an embedding, and for a hyperelliptic curve its fibers have generic size two. Thus the curve automorphism has order at most two, inconsistent with the square `−1` on the Jacobian.

### The one-plus-three Gaussian cases

The two real Weil types still under consideration have a single elliptic factor and a threefold factor in the trace −20 class. The reduced resultants are 2 (180 points) and 3 (179 points). By the gluing-exponent bound in Howe–Lauter, the kernel on the elliptic factor of the polarization restricted from the Jacobian is the full `d`-torsion with `d` dividing the respective resultant. The two restricted polarization kernels are identified by the gluing anti-isometry. The relevant `d` is 2 or 3, respectively; `d=1` would split the principal polarization. Thus the threefold's restricted polarization has degree `d²`.

Frobenius `−10+i` generates the Gaussian order. [Deligne's ordinary equivalence](https://publications.ias.edu/sites/default/files/Number6.pdf) gives a free rank-three Gaussian module (the order is a principal ideal domain) and identifies the restriction with a positive integral Hermitian form of determinant `d`. A norm-one vector splits off a principally polarized elliptic curve from the threefold, and also from the original Jacobian: the gluing subgroup lives in the polarization kernel and has no component on that principal factor.

Two exact enumerations show that at determinant three every form has a norm-one vector, and at determinant two all forms without a norm-one vector are isometric to the Gaussian module
`L = { z in Z[i]^3 : z1+z2+z3 = 0 mod (1+i) }` with its standard norm. To enumerate, take a shortest primitive vector first and extend to a basis. Its norm `a` is at most 2 by the six-dimensional Hermite bound `2/3^(1/6)`. Subtract Gaussian multiples of it from other basis vectors to reduce the first off-diagonal entries modulo `a`. The rank-two Schur complement scaled by `a` is integral, of determinant `ad`; the four-dimensional Hermite bound `sqrt(2)` bounds its first norm by `sqrt(2ad)`. Reduce its single off-diagonal entry in the same way and solve its determinant equation for its second diagonal. The inverse-matrix Cauchy bound supplies a finite coordinate box for all norm-one and norm-two vectors. The checks include explicit change-of-basis matrices to the displayed module. Overcounts are harmless.

For each coordinate `j`, negating `z_j` preserves `L` and acts as identity on the discriminant module `L#/L`: pairing a dual vector with `(1+i)e_j` shows that `2z_j` is divisible by `1+i`. The corresponding polarized involution therefore acts trivially on the polarization kernel and descends through the gluing, acting as identity on the elliptic factor. Each has plus-eigenspace dimension three. It cannot itself be induced by a curve involution: its quotient would have genus three, impossible by Riemann–Hurwitz for a genus-four curve. Strong Torelli forces each *negative* involution to be induced by a curve involution. Their product consequently must come from the curve, but its plus-eigenspace again has dimension three (it is minus identity on the elliptic factor and identity on the triple). This is a contradiction.

### Lower witness

Normalize the fiber product `y²=x³+x+14`, `z²=x³+9x²+78x+79` over F101. The cubics are squarefree and coprime, so the two degree-two maps have six distinct finite branch points and share infinity. The connected degree-four cover has inertia two at each of seven geometric branch points; Riemann–Hurwitz gives genus four. Direct evaluation finds 174 affine points. There are two points at infinity because both cubics have leading coefficient one, so their quotient has square leading local unit. This gives 176.

## Reproduce

With Python 3 and SymPy:

```sh
python3 weil.py
python3 gaussian101_isometry.py
python3 independent.py
```

The [replay output](results.txt) includes the alternative Gaussian enumeration and a direct square-count witness check. This is an independently replayable bound, not an externally peer-reviewed result.
