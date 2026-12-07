# Exact maximum for hyperelliptic genus-four curves with a triple elliptic map over F101

**The maximum is 165 points** among smooth genus-four hyperelliptic curves over F101 with an F101-defined degree-three map to an elliptic curve. The exhaustive upper bound and an explicit curve agree. In particular, the [last 177-point Weil type](../bielliptic/) cannot be realized by a hyperelliptic curve. The unrestricted interval stays **[176,178]**.

## Why two forms suffice

Let f:C→E be the degree-three map and ι the hyperelliptic involution on C. The hyperelliptic quotient is a genus-zero curve over F101, hence a projective line. On the Jacobian ι acts by −1, so f∘ι = U−f for some F101-point U of E; one may establish the identity using an Abel–Jacobi map based at any rational point, which exists by the Weil bound. The involution P↦U−P on E also has a genus-zero quotient with four geometric branch points. Thus f induces a degree-three map R between the two quotient lines. The original C is the normalization of the pullback: its function field contains the separable quadratic field of E over the target line, and the separable cubic field of the source line. Those fields have coprime degrees, so their compositum has degree six and equals the function field of C.

At each of the four target branch points, the branch points in the double cover C of its source line are precisely the preimages of odd multiplicity under R. A degree-three fiber has multiplicities (1,1,1), (2,1), or (3); its contribution is respectively 3, 1, or 1. Since C has 10 geometric branch points, exactly one of those four fibers is ramified. Its target branch point is rational by uniqueness, and the unique point of E above it is rational. Translate that elliptic point to O. The elliptic involution then becomes negation and the special fiber is over ∞ in a short Weierstrass model E:v²=u³+A u+B. The rational points in the pole fiber of R can now be placed as follows.

* **One triple pole:** Send its unique point to ∞. Then R is a cubic polynomial. Since cubing permutes F101*, scale x to make the leading coefficient 1, then translate x to remove the quadratic term. We scan R=x³+c x+b.
* **One double and one simple pole:** Send them to 0 and ∞ respectively. Then R=a x+b+c/x+d/x² with a and d nonzero. Scale x to make a=1. We scan R=x+b+c/x+d/x² with d≠0.

For the polynomial form, the point count on every admissible pullback is 102 + Σχ(R(x)³+A R(x)+B), summed over all x∈F101, including one point over ∞ in the 102 baseline. For the mixed-pole form, sum over x≠0 and add χ(d), since the even pole at 0 gives a local square-class equal to d³. The pole at ∞ is odd and contributes one point. Here χ is the quadratic character with χ(0)=0. At all finite nonpole preimages of target branch points the fiber is simple, because the unique exceptional target fiber is at ∞. The scans include degenerate equations too, using the same score formula: their scores are only used for an upper bound on admissible models.

## Exhaustion and witness

We only need elliptic curves with at least 102 points. The complementary threefold of Jac(C) has integer trace at least −60 by the Weil bound, and #C≤#E+60. A target with fewer than 102 points cannot threaten 165. There are 109 elliptic classes with at least 102 points, enumerated by nonsingular short models and their F101-rescalings. Each scan checks 10,201 polynomial and 1,020,100 mixed-pole parameter tuples per class: **112,302,809** tuples. The histogram sum and independent direct evaluation agree on every class's two maxima, including the maximum 165.

Set N=x³+50x²+2x+24. The curve **y²=N(N²+8x⁴)** has squarefree right-hand side of degree 9. Its displayed map to **v²=u³+8u** is u=N/x², v=y/x³; the equality follows by substitution, and the degree is three because the map on quotient lines has degree three. The character sum is 63, giving 165 rational points on the smooth projective model. [The witness check](witness.py) counts directly on the degree-nine equation.

## Consequence at 177 points

The remaining real Weil polynomial at 177 is (T+17)(T+19)²(T+20). For the trace −20 elliptic factor, the reduced resultant against the complementary squarefree polynomial is |(−20+17)(−20+19)|=3. [Howe–Lauter's elliptic splitting result](https://math.mit.edu/~drew/vantage/HoweSlides.pdf#page=36) therefore gives a map to a trace −20 elliptic curve of degree dividing three. The degree cannot be one by genus, so it is three. The new bound excludes a hyperelliptic source. Together with the [178-point obstruction](../pure178/), any genus-four curve here with more than 176 points must be nonhyperelliptic. This does not decide whether such a curve exists.

## Replay

```sh
python3 curves.py > /tmp/f101-elliptic.txt
c++ -O3 -std=c++17 all.cpp -o /tmp/f101-hist
c++ -O3 -std=c++17 verify.cpp -o /tmp/f101-direct
/tmp/f101-hist < /tmp/f101-elliptic.txt > /tmp/f101-max.txt
diff /tmp/f101-max.txt all-results.txt
cut -d' ' -f1-5 /tmp/f101-max.txt > /tmp/f101-columns.txt
/tmp/f101-direct | diff - /tmp/f101-columns.txt
python3 witness.py
```

OpenMP is optional. The witness check uses SymPy; the exhaustive scans do not.
