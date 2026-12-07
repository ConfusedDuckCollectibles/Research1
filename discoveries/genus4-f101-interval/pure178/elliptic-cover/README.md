# The largest double cover of the trace −19 elliptic curve over F101 has 176 points

For smooth genus-four curves over F101 admitting a rational degree-two map to an elliptic curve of trace −19, the maximum number of rational points is **176**. An exhaustive search evaluates 5,359,625,802 normalized sections, verifies every high-scoring smooth candidate, and finds two normalized 176-point equations. This rules out thirteen more classes from the [178-point list](../README.md). Only **six** classes remain at 178, all with trivial rational curve automorphism group. The unaffected global bound is still **176–178**, not an exact maximum over all genus-four curves.

## Complete search space

The trace −19 ordinary elliptic isogeny class has Frobenius order of discriminant −43, the maximal imaginary quadratic integer ring of class number one. Hence every curve in that class is F101-isomorphic, with an origin chosen, to

    E: y² = x³+x+35.

It has 121 rational points, none of its affine points have y=0, and multiplication by 3 is bijective on E(F101). A separable double cover of E has genus four precisely when its geometric branch divisor is reduced of degree six. Such a cover is specified by a degree-three square root line bundle L, the branch section of L², and a field-constant square class. The translations on E(F101) act transitively on degree-three rational line bundles because multiplication by 3 is bijective. Therefore, after translating the base, we may take L=O(3O) with O the curve origin. The sections of O(6O) are represented by

    h = A(x)+B(x)y, deg A ≤ 3, deg B ≤ 1.

The divisor of the section is (h)+6O. It is reduced at O precisely when h has pole order 5 or 6. Normalize the leading nonzero coefficient of B to 1 when B is nonzero. If B=0, require deg A=3 and normalize its leading coefficient. The square and nonsquare constant multiples are the two twists of each cover, both covered by considering absolute score. If B≠0 the isomorphism y↦−y followed by h↦−h sends A to −A while retaining B. Thus when a3 is nonzero we take it in 1 through 50. If a3=0 we retain all remaining A (even if there are repeats); that case is permitted only when B is linear. No curve is lost. The number of coefficient choices scanned is

    101 · 51 · 101³ + 50 · 101³ + 101³ = 5,359,625,802,

with the three terms representing monic linear B, constant B=1, and B=0.

## Point count and smoothness test

For a reduced section, at an affine rational point of E, the local contribution to the point count is 1+chi(h), where chi is the quadratic character with chi(0)=0. Indeed a zero of h is then simple and is a branch point. At O, if a3≠0 the pole is even and the leading coefficient is a3; otherwise it is odd and the contribution is one. The resulting pair of twist counts is 121 ± score, where the score is chi(a3) plus the character sum over the 120 affine points.

The scan intentionally applies that formula to nonsmooth sections as well, but it discards them before interpreting any score as a curve count. For B=0, the cubic A must be squarefree and coprime to F=x³+x+35. For B≠0, write N=A²−FB² and G=gcd(A,B). If G is nonconstant, its only possible root is a simple root of B. It must not lie over a branch of x:E→P¹, and the two zeros over this root both have order one exactly when N has order two there. Away from G, a norm root must have order one; at a root of F with B nonzero this is equivalent to order one in the elliptic local parameter y. Thus the conditions are that Q=N/G² is squarefree, gcd(Q,G)=1, gcd(G,F)=1, and the stated pole test at O holds. This is the independent filter in [verify.py](verify.py). Each retained score is also recomputed directly at all 120 affine points by that script.

Both scanning orders and both AVX512 lookup implementations emit identical sorted output for absolute scores at least 50, covering every candidate that could improve on 176. All apparently much higher scores (118–121) fail the branch-divisor test. The largest score passing the test is 55, attained by two sections, both B=0. One gives the fiber product

    y²=x³+x+35,
    z²=x³+38x²+98x+32.

The two cubics are squarefree and coprime; the degree-two map to E has six simple branch points and therefore genus four. The normalized fiber product has 174 affine points and two points over infinity. [witness.py](witness.py) verifies its count without using the scan.

## Consequence for 178 points

In the remaining pure E^4 Jacobian type, any elliptic quotient belongs to the same trace −19 elliptic isogeny class. The [genus-two calculation](../double-cover/README.md#3-which-polarization-cases-remain) left thirteen polarized forms whose Torelli-compatible involution has elliptic quotient, plus six forms whose polarized group is just {±1}. This search eliminates the thirteen with elliptic quotient; the other six are the Schiemann catalogue labels **15, 17, 24, 25, 28, 29**. They require a test that does not assume an involution.

## Reproduce

The portable C++17 scan uses a table of pairwise character sums and loops over x before aggregating the coefficient grid; OpenMP is optional. The faster AVX512 VBMI scan uses a different accumulation order and can use either rotated tables or byte permutations. It checks a deterministic sample of vectors against direct scalar summation. The two AVX512 modes and the portable scan agreed byte for byte.

```sh
g++ -O3 -std=c++17 -fopenmp portable.cpp -o /tmp/f101-portable
OMP_NUM_THREADS=4 /tmp/f101-portable | LC_ALL=C sort > /tmp/f101-sections
sha256sum /tmp/f101-sections
python3 verify.py /tmp/f101-sections | diff - audit.txt
python3 witness.py | diff - witness.txt

# Optional cross-checks on hardware supporting AVX512 VBMI.
g++ -O3 -std=c++17 -march=native -fopenmp scan.cpp -o /tmp/f101-scan
OMP_NUM_THREADS=4 /tmp/f101-scan 0 0 103 50 | LC_ALL=C sort | diff - /tmp/f101-sections
OMP_NUM_THREADS=4 /tmp/f101-scan 1 0 103 50 | LC_ALL=C sort | diff - /tmp/f101-sections
```

The full sorted log has SHA-256 `9b5b2a06bdec428b27074b40a0e6ab89bbc71c55c576ec1dc9044d216a286872`. This computation has not been externally peer reviewed.
