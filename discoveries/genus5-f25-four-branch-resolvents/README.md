# The four-branch A₄ resolvent has one surviving zeta function

This is a further restriction on the [71–72 point genus-five problem over F₂₅](https://manypoints.org/Details.aspx?g=5&q=25), not a resolution. The [preceding reduction](../genus5-f25-cubic-resolvents/) leaves a constant A₄ closure Z→E, with E an elliptic curve of trace −6, quartic quotient C, and cyclic cubic quotient X=Z/V₄. This note treats the case in which all four geometric branch points have order-three inertia. We show that in this case **X must have 40 rational points and all four branch points must be rational**. Moreover:

- Frobenius on X has polynomial (T²+6T+25)³(T²−2T+25)².
- The V₄ extension Z→X is étale and every rational point of X splits completely. Z would have 160 rational points and no closed points of degree two.

- X also cannot be hyperelliptic: six of the seven candidate equations fail the 2-torsion action test, and the remaining curve has only one nontrivial completely split étale double cover, not the three required for V₄.

We do not show that a V₄ extension with these properties exists, or eliminate the other primitive cases.

## 1. Which base curves and cubic fields enter the search?

Write W for the two-dimensional subspace of J(X)[2] defined by the character group of Z/X. It is rational, and the cubic deck transformation on X permutes its three nonzero elements. For each nonzero η in W the corresponding étale double cover has a four-dimensional Prym with scalar Frobenius −5 (the standard A₄ representation calculation in the previous note). The [étale Prym 2-torsion identification](https://math.univ-cotedazur.fr/u/pauly/gfour.pdf), P[2] ≅ η⊥/〈η〉, implies that F−I maps η⊥ into 〈η〉. Every element of J(X)[2] is in one such η⊥, so the image of F−I is contained in W. In particular its rank is at most two and its square is zero modulo two. The image on the pulled-back J(E)[2] is both fixed by the cubic deck transformation and in W, hence zero. We therefore need only consider the two trace −6 elliptic isomorphism classes with 4 rational two-torsion points.

Since the field contains cube roots of unity, any cubic resolvent in this case is a Kummer cover. The weighted branch divisor is D₁+2D₂ with D₁,D₂ reduced, disjoint effective rational divisors of degree two. This uses the necessary condition that the branch-weight sum be divisible by three. Each Dᵢ consists of a pair of distinct rational points or a quadratic conjugate pair. In each E model there are 496+304=800 choices. To reduce repetitions, translate D₂ to the first representative in its E(F₂₅)-orbit (28 orbits in each of the two curves) without restricting D₁. For every pair consider the three constant twists.

In terms of the elliptic group law, let S₁,S₂ be the sums of D₁,D₂ and choose the unique rational R with 3R=S₁+2S₂ (multiplication by 3 is invertible on the order-32 group). For a degree-two divisor D of sum S, a chord divided by the vertical line at S gives a function g_D of divisor D−S−O. For two points U,V the same chord–vertical construction gives M(U,V) with divisor U+V−(U+V as a group sum)−O. The function used for the cover z³=f is
```
f = g_D1 · g_D2² · M(S1,S2) · M(S1+S2,S2) / (M(R,R) · M(2R,R)).
```
Its divisor is D₁+2D₂−3R−3O. The code handles vertical chords and O directly.

## 2. Point counts and the 2-adic obstruction

Counting fibers uses leading local units and orders of the individual lines modulo cubes. At a point of nonzero order modulo three the normalized fiber contributes one point. Otherwise its leading unit contributes three points if a cube and zero if not. Series at tangent points and at O give the exact local orders; this avoids discarding zeros of individually canceled line factors.

Let Q(U)=det(U−(F−I)) on the ten-dimensional Tate module. If m≥3, every principal m-minor of F−I is divisible by 2^(m−2), from the rank bound modulo 2. Since (F−I)² is divisible by 2 as an integral 2-adic matrix, every eigenvalue of F−I has 2-adic valuation at least 1/2. Thus the coefficient of U^(10−m) is also divisible by 2^ceil(m/2). We impose both necessary tests. Point counts through degree four recover the Weil polynomial, using reciprocity after removing the known elliptic factor. Intermediate counts impose the coefficients already determined by the available traces.

| Filter | Equations including twists |
| --- | ---: |
| Orbit-reduced disjoint branch pairs | 128,112 |
| Rational count in {40,44,48,52,56,60,64,68} | 8,541 |
| 2-adic tests through degree two | 4,491 |
| Through degree three | 3,503 |
| Full polynomial test through degree four | 311 |
| Closed-place splitting tests | 47 |

These equation counts are not counts of isomorphism classes.

## 3. Closed-place splitting tests

Over any extension of degree j, write e=#E, B for the number of rational branch points, n=#X, and i, v, w for the numbers of unramified rational points of E with identity, double-transposition, and 3-cycle Frobenius, respectively. Since the group is constant A₄, a rational branch point has decomposition group equal to its order-three inertia (its normalizer is itself), and contributes one point to X and two to C. The quartic and cubic permutation characters give
```
n = 3(i+v)+B
#C = e+3i-v+B
v = (n+8(-5)^j)/4
i = (n-4B-24(-5)^j)/12.
```
The last two formulas use #C−#E=−8(-5)^j. These equations fix all three unramified counts over each extension. To recover the number of closed places of exact degree j and each type, subtract the contributions of lower-degree places: a place of degree d dividing j contributes d points with Frobenius raised to the power j/d. The three resulting counts must be nonnegative multiples of j. We check through degree 12; the sole surviving point-count sequence already remains after degree four.

The resulting sequence for X is (40,760,15208,392056) in extension degrees one through four, giving the polynomial stated above. At degree one, (i,v,w)=(12,0,16) and B=4. Every rational point of X comes from a fully split base point or an order-three branch with no additional residue extension. Since 160 is 4×40, this gives #Z=160. Its trace decomposition is H¹(Z)=H¹(X)+three copies of the maximal summand of H¹(C), giving #Z(F₆₂₅)=760−3·200=160 as well. Consequently the degree-two count on Z is zero.

## Reproduction and limits

Run `bash run.sh` with a C++17 compiler and Python 3 (standard library). The field enumeration runs in two presentations of F₂₅; the normalized count sequences and survivor counts must match. The closed-place filter is implemented separately with integer arithmetic in `orbit.py`. `reference.txt` records the checked results. The 47 survivors pass necessary arithmetic conditions only. In particular, determining whether their rational points generate enough of the Jacobian modulo two to prevent a completely split étale V₄ cover is outside this calculation. The result is not externally peer reviewed.

The exact surviving equations in the F₂₅ presentation with w²=2 are listed by branch coordinates and constant twist in `survivors-f25sqrt2.txt`; coordinate encoding is a+5b for a+bw, and (−1,−1) denotes O. The primitive constant for the twist is selected by the code's field constructor.

## 4. Excluding the hyperelliptic resolvents

If X is hyperelliptic, its involution commutes with its cubic deck group and descends on E as P↦S−P. This follows from the action −1 on the Jacobian; the term S is a translation. The involution preserves the Kummer branch weights. Of its four geometric fixed points on E, those in the branch divisor contribute one fixed point each on X; all others contribute three. The latter assertion follows because an order-two action commuting with the cyclic deck action on a three-point fiber is trivial. A hyperelliptic involution needs 12 fixed points, so none can be in the branch divisor. It must then exchange the two points within each Dᵢ, hence S₁=S₂. Conversely for S₁=S₂ the quotient coordinate v on E is the x-coordinate following translation by a geometric half of S. The cubic equation becomes u³=λ(v−v₁)/(v−v₂); this is rational in u after solving for v, and realizes X as a double cover of the line.

Seven of the 47 listed equations have S₁=S₂. In six of the seven, none of the four fixed points downstairs is rational. Because E[2] is rational, Frobenius permutes the four into two pairs. Since Frobenius has order at most two on J(X)[2], it must have order at most two on the 12 geometric Weierstrass points: the permutation representation on their even subsets modulo complement is faithful (use the classes of two-element subsets). In these six cases it therefore has six transposed pairs. On J(X)[2] this gives rank four for F−I (rank five on the even subset space, reduced by one on quotienting by the all-ones vector), contrary to the bound of two.

For the remaining equation all four fixed points of E are rational and all three points of X above each one are rational. Translate by a rational half of S and substitute
`v=(v₂u³−λv₁)/(u³−λ)`
in the elliptic equation, clearing the fourth power of the denominator. Move one of the 12 rational roots to infinity to obtain an odd degree-11 hyperelliptic equation. Enumerate all 1,023 nonzero 2-torsion classes using even subsets of the 11 finite branch points. Each is represented by a product of its linear factors; use the twist that splits infinity. At a finite Weierstrass point, use the leading unit of any vanishing factor (reciprocal of the derivative of the hyperelliptic polynomial there). This determines splitting at every rational point by square class. Exactly **one** nonzero class splits all rational points. An étale V₄ cover would require three nonzero such classes. This last check is independently replayable by `python3 hyper.py`.
