# Two primitive A₄ cases cannot reach 72 points over F₂₅

A genus-five curve with 72 points over F₂₅ cannot have a constant A₄ quartic Galois closure over an elliptic curve with **two or three** geometric order-three branch points. The obstruction is point-count monotonicity in the first quadratic extension, plus a Cauchy–Schwarz bound on the cubic resolvent's Frobenius traces. No enumeration of cubic equations or assumption about their Jacobians' rational 2-torsion is needed.

This does not settle [the 71–72 point gap](https://manypoints.org/Details.aspx?g=5&q=25). The four-order-three-branch constant A₄ case and geometric S₄ are not excluded here.

## Setup

The [previous reduction](../genus5-f25-primitive-obstruction/) forces a separable degree-four map C→E with E of trace −6 and with eight remaining Frobenius eigenvalues −5 on H¹(C). Thus, writing C_j and E_j for point counts over F_(25^j), C_j−E_j=−8(−5)^j. Suppose the arithmetic and geometric monodromy are both A₄. Let Z be the full Galois closure and X=Z/V₄ the cyclic cubic resolvent. As in the [earlier cubic analysis](../genus5-f25-cubic-resolvents/), the only nontrivial inertia is order two (double transpositions) or order three, and the number of geometric branch points is four. If b have inertia of order three, the genus of X is b+1.

## 1. The first two counts of the closure

Over each extension, count the rational points in each fiber above a rational point of E. The decomposition group of a ramified point normalizes its inertia; for order three it equals the inertia, while for order two it is either the inertia or V₄. Inertia orbits on each coset space give the geometric points; a Frobenius coset in the decomposition group acts on those orbits, and fixed orbits give rational points.

| Type above a rational base point | #C in fiber | #X in fiber | #Z in fiber |
|---|---:|---:|---:|
| Unramified identity | 4 | 3 | 12 |
| Unramified double transposition | 0 | 3 | 0 |
| Unramified 3-cycle | 1 | 0 | 0 |
| Order-two inertia, equal to decomposition group | 2 | 3 | 6 |
| Order-two inertia, decomposition group V₄ | 0 | 3 | 0 |
| Order-three inertia | 2 | 1 | 4 |

Each row satisfies #Z = #X + 3(#C−1). Summing gives Z_j = X_j−24(−5)^j. In particular Z_1=X_1+120 and Z_2=X_2−600. Since Z_2≥Z_1, necessarily

**X_2−X_1 ≥ 720.**

Also the row-wise difference #X−(#C−1) is always nonnegative. It is at least two at every rational order-two branch. Since C_1−E_1=40, this gives X_1≥40. When b=3, the one remaining order-two branch is rational, so X_1≥42.

## 2. An upper bound contradicts monotonicity

Write n=X_1. The elliptic factor on H¹(X) has trace −6, and the other b conjugate pairs have real traces x_1,…,x_b. Their sum is 32−n. For an eigenvalue pair with product 25 and trace x, the sum of its squares is x²−50. Consequently

```
X_2 = 626 + 50(b+1) − 36 − sum(x_i^2)
    ≤ 640 + 50b − (n−32)^2/b.
```

The resulting upper bound for X_2−n decreases for n≥40. For b=2 use n≥40 to obtain at most **668**. For b=3 use n≥42 to obtain at most **2144/3 = 714⅔**. Both are strictly below 720.

For a separate cross-check, the earlier [exact enumeration](../genus5-f25-cubic-resolvents/) gave X Weil polynomials W³ and (T+5)²W³, respectively, with W=T²+6T+25. They predict closure counts Z_1,Z_2 of (164,68) and (174,18), directly exhibiting the contradiction. This is a cross-check, not a premise of the proof.

As an additional consequence of the same bound, for b=4 one has n≤48: n=49 makes the bound on X_2−n only 2875/4, below 720 (and it decreases thereafter). The [four-branch enumeration](../genus5-f25-four-branch-resolvents/) already forces n=40 in that case; the argument here does not exclude it.

## Replay

`python3 verify.py` (standard library) independently constructs the permutation action on all coset spaces, checks the six fiber identities, and computes the rational inequalities and the earlier zeta-function check. Expected output is in `results.txt`. The proof has not been externally peer reviewed.
