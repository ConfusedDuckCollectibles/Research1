# The 119-point genus-four question over F₆₁: remaining case

**Follow-up:** [The stable cases have now been completed, proving the maximum is 118.](../../breakthroughs/genus4-f61-maximum/)

The published bound is [118–119](https://manypoints.org/Details.aspx?g=4&q=61). **This does not settle the maximum.** We reduce a possible 119-point curve to a non-Galois cubic cover of one of three explicit elliptic curves, with a geometrically stable Tschirnhausen bundle. The stable cases are not exhausted here.

## Reduction

For 119 points, a real Weil polynomial has four real roots (t_i) summing to −57. Shifting by 16 gives four positive roots summing to 7, all at least (16−2\sqrt{61}). Maclaurin bounds restrict the second, third and fourth elementary symmetric coefficients to 0–18, 0–21 and 0–9. The rational-isolation replay in `weil.py` leaves 11 polynomials. It also verifies Howe's 118-point witness.

Nine of the 11 admit a partition of distinct factors with reduced resultant 1 and hence cannot be Jacobians ([Howe–Lauter, Theorem 2.2 and Lemma 2.10](https://arxiv.org/abs/1202.6308)). The two others are:

- `(T+15)^2 (T^2+27T+178)`: the reduced resultant is 2. The same theorem requires a double cover of a genus-two curve. Riemann–Hurwitz gives exactly two geometric branch points, so zero or two are rational. Every unramified rational base point has zero or two rational lifts. The curve has an even number of rational points, ruling out 119.
- `(T+12)(T+15)^3`: the reduced resultant is 3. Proposition 2.5 forces a degree-three map to an elliptic curve of trace −12. It cannot be cyclic over F₆₁: the tame cyclic cover has exactly three geometric branch points by Riemann–Hurwitz. The point count modulo 3 would equal the number of rational branch points, which cannot be 2 if the geometric branch divisor consists of three distinct points.

An irreducible cubic cover in characteristic 61 is tame from the perspective of local ramification, and its cubic-algebra presentation uses the rank-two Tschirnhausen bundle of degree 3 ([Miranda](https://www.math.colostate.edu/~miranda/preprints/TripleCoversInAG.pdf)). If geometrically unstable, the unique maximal destabilizing subline descends; its degree is at least 2, larger than the quotient degree. The extension splits since the relevant line bundle of homomorphisms has positive degree on an elliptic curve. Writing the split bundle as (L\oplus M) with `deg L >= 2`, the cubic section requires a nonzero coefficient in (H^0(M^2/L)) to avoid a section component. This forces `deg L = 2`, `deg M = 1`, and (L=M^2). Conversely these are the only split shapes that need testing.

## Exact split-bundle search

Translate the base so (M=\mathcal O(\infty)) and divide by the nonzero leading cubic coefficient. In the total space of (M) the cover is the zero locus of a monic cubic in z whose other coefficients have pole bounds 1, 2 and 3. Characteristic 61 permits removing the constant-in-x quadratic z term. The model becomes
```
z^3 + (b*x+c)*z + d*y + e*x + f = 0
```
over a curve (y^2=x^3+Ax+B). At infinity the fiber equation in a local frame is `w^3+b*w-d=0`, which has the same count as the sign-reversed constant. The finite field replay chooses elliptic representatives by scaling Weierstrass models and tests all (b,c,e,f) with (d) in zero or one of the three nonzero cube classes; scaling z realizes this normalization. It checks distinct rational roots at every point of the base. Cases with singularities are not excluded in the count, so zero hits at 119 is sufficient.

The three elliptic models ((A,B)=(2,0),(3,24),(6,8)) each have 74 points. For each, 55,383,364 normalized coefficient vectors were tested, and none scored 119; reversed point order and a separate modular addition path agreed.

```sh
python weil.py          # requires SymPy
c++ -O3 -std=c++17 split.cpp -o split && ./split
```

Not externally peer reviewed. The unresolved stable-bundle search is essential; this is not a claim that 118 is the maximum.
