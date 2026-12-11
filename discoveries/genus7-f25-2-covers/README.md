# Exactly 84 points for a class of genus-seven curves over F25

**Result.** Among smooth, projective, geometrically connected genus-seven curves over the field with 25 elements that admit a Galois map to the projective line with group `(Z/2Z)^r` over that field, the largest possible number of rational points is **84**.

The 84-point record was already known. The new part is an exhaustive upper bound for an entire construction: adding square roots of rational functions to the field of the line cannot produce a genus-seven curve with 85 or more points. This does **not** prove that 84 is the maximum among all genus-seven curves. It does not apply when the quotient has positive genus, the geometric automorphisms do not give the stated Galois map over F25, or the Galois group has a different form.

[Howe's construction paper, §5](https://arxiv.org/abs/1609.01838) studies two specific constructions using three square roots and already obtains the known lower bound (Table 3). We check all three-square-root branch patterns, including closed points of degree greater than one, and the independent two-square-root case. The [manYPoints entry](https://manypoints.org/Details.aspx?g=7&q=25) is for the unrestricted problem.

## Proof reduction

Let `B` be the number of geometric branch points. The characteristic is 5, so every nontrivial tame inertia subgroup is cyclic of order two. Riemann–Hurwitz gives

```text
2g - 2 = -2·2^r + B·2^(r-1).
g - 1 = 2^(r-2)·(B - 4).
```

For `g = 7`, rank four or higher is impossible. Rank one has at most `2(25+1)=52` points. The remaining ranks have exactly ten and seven geometric branch points, respectively.

Over this field, a quadratic subextension is specified by its selected branch places, whose degrees have even sum, and a square or nonsquare constant. More generally, choose a basis of independent quadratic subextensions. Each closed branch place records a nonzero column of the basis's incidence matrix. Independence of the branch rows ensures geometric connectedness: no nontrivial product has a branchless squareclass. All twists are covered by the two possibilities per basis row. Monic prime factors represent the finite places; the parity of their total degrees per row determines the incidence at infinity.

## Two square roots

For a rank-two cover, let the three quadratic quotient curves have genera `g1,g2,g3` and point counts `N1,N2,N3`. The character decomposition, or counting above each rational base point, gives

```text
g1 + g2 + g3 = 7,
N(C) = N1 + N2 + N3 - 2·26.
```

If one quotient has genus zero, then it has at most 26 points and the original curve has at most 52. Otherwise the partitions are (1,1,5), (1,2,4), (1,3,3) and (2,2,3). Every quadratic quotient has at most 52 points because it maps to the line with degree two; genus one and two also have the Weil bounds 36 and 46. Therefore (1,1,5) and (1,2,4) give at most 72 and 82 points, respectively.

Choose a rational infinity outside the ten branch points. In each remaining case one can use functions `s·h·q` and `t·h·r`, where `h` is their monic common quadratic, and `h,q,r` are squarefree and pairwise coprime. For (1,3,3) use a genus-one and a genus-three quotient, of degrees 4 and 8, and their product modulo squares has degree 8. This forces the common degree to be 2, and the residual degrees to be 2 and 6. The (2,2,3) case similarly gives residual degrees 4 and 4. Completing the square and multiplying the coordinate by a nonzero field element normalizes `h` to `x²-1` or `x²-u`, with `u²=2` and `u` a nonsquare in F25. Constants absorbed by the coordinate change are covered by the independent twists.

- For (1,3,3), a putative 85 points requires the elliptic quotient to have at least 33 points and **both** genus-three quotients to have at least 49. One exhaustive implementation sweeps monic sextic coefficients with provable partial-cost bounds. A separate implementation enumerates allowed values of the sextic at six points and interpolates the remaining coefficients. Each has the same **61** squarefree, coprime-to-`h` eligible residual sextics (36 split, 25 nonsplit). Pairing with the 82 and 86 eligible twisted quadratics yields no curve with 85 points.
- For (2,2,3), a coefficient enumeration in two representations of F25, and a separate interpolation of quartics followed by direct rational-fibre counts, agree on the upper bound. Both find 22 normalized pairs with 84 in the split-common-quadratic chart, none in the other chart. These are not 22 nonisomorphic curves. The independent check needs only quartic pairs whose two genus-two counts add to at least 84: the third factor has at most 52.

At a shared root of `h`, counting solutions in the singular fibre product would be wrong. The independent replay counts the lifts on the normalization using the residue square root of the ratio of the two unit factors. The same conventions give the point counts at infinity.

## Three square roots

The seven geometric branch points are a partition into degrees of closed places. At least four distinct closed places are necessary, since the nontrivial degree-parity equation lowers the dimension by one. There cannot be just one odd-degree place, because its inertia column would vanish. The possible degree patterns are precisely those in the table. Each has at least two rational branch points, so we can move two to 0 and infinity; if there are at least three, we also move one to 1. This only overcounts equivalent models and cannot miss a cover.

For each branch configuration, enumerate all three-dimensional subspaces of the degree-parity kernel, retaining full support, and all eight constants in twist coordinates. Exact finite-field enumeration of the monic irreducible degree-2, 3 and 4 polynomials gives 300, 5,200 and 97,500, respectively. Equal-degree closed factors are chosen without replacement. The table counts model setups before quotienting by isomorphisms.

| Closed point degrees | Branch setups | Row spaces per setup | Largest point count |
|---|---:|---:|---:|
| (1,1,1,1,1,1,1) | 8,855 | 590 | 84 |
| (1,1,1,1,1,2) | 75,900 | 80 | 76 |
| (1,1,1,1,3) | 119,600 | 10 | 72 |
| (1,1,1,2,2) | 44,850 | 10 | 84 |
| (1,1,1,4) | 97,500 | 1 | 52 |
| (1,1,2,3) | 1,560,000 | 1 | 68 |

Unramified rational base points have either eight or zero rational lifts. At a rational branch point, test the residue squareclasses modulo its inertia column, giving four or zero. Monicity makes the unit residues at infinity equal to the chosen twists. Rank-three outputs match in two independent field encodings. A third computation generates row spaces by spans of triples instead of row reduction and matches the **full** point-count histograms by summing the point traces of the seven quadratic characters rather than by computing the lifts directly.

## Witnesses and replay

For instance, in F25 with `u²=2`, take the normalization of the fibre product given by

```text
y² = (x²-1)(x⁴+x²+1)
z² = (x²-1)(x⁴+u x³+x²+u x+1).
```

Its quadratic genera are (2,2,3). Direct normalized-fibre counting gives 84. A second explicit 84-point check for rank three uses branch points (0,1,2,3,4,u,∞) and the squareclasses `u·x`, `u(x-1)(x-4)(x-u)` and `u(x-2)(x-3)(x-u)`. These witnesses certify attainment; we do not claim priority for the lower bound.

Run `bash run.sh` with a C++20 compiler and Python 3. It builds in a temporary directory, compares complete outputs between field representations, then checks independent methods and the literal witnesses. No external data or packages are needed. The tests rely on exact field arithmetic rather than floating point.

Prepared with AI assistance. Not externally peer reviewed.
