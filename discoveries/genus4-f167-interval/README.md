# Genus four over F167: 265 points, with one possible 266-point type

The smooth genus-four maximum is **265 or 266**. An explicit double cover below attains 265. If a curve attains 266, its real Weil polynomial is necessarily **(T² + 49T + 599)²**. This does not settle whether that last isogeny class contains a Jacobian.

[Follow-up: the 266-point candidate has no extra geometric automorphisms.](automorphisms/)

[Mass bound: at most 43 polarized candidates survive.](polarization-mass/)

[Exact catalogue: 26 possible polarized candidates remain.](polarization-catalogue/)

[Complex Schottky check: all 26 lifts are non-Jacobians; reduction remains open.](complex-schottky/)

## A 265-point curve

Over F167 take the normalization of

    y² = x³ + 5x + 126,
    z² = 5(71x³ + 53x² + 53x + 73 + (x+82)y).

The elliptic cubic is nonsingular. The norm of the second right-hand side after removing the constant 5 is a squarefree sextic; its coefficients in ascending order are (119,47,82,70,151,10,31). Consequently the unscaled function has six simple zeros on the elliptic curve, and its pole of order six at infinity is unramified. Riemann–Hurwitz gives genus four. The affine point count is 263; there are two points at infinity. Two exact implementations check the count and the coprimality tests.

## Necessity of the last 266-point type

The [preceding discriminant −43 calculation](../genus4-f101-interval/cm43-spectrum/) bounds the maximum by 266. For a 266-point curve, write its four real Frobenius eigenvalues as `d_i−26`; then `sum d_i=6`. All the `d_i` are strictly positive by the Weil bound. Enumerate integer elementary symmetric coefficients using the fixed positive sum (the equal-root extremum bounds each coefficient) and retain exactly the polynomials with all real roots in the shifted Weil interval. The script uses rational isolating intervals and checks that no nonzero separation is ambiguous. This produces seven types. Four are excluded by a factor partition with reduced resultant one: the complementary subvarieties would give a polarized product, impossible for a smooth Jacobian. See [Howe–Lauter](https://aif.centre-mersenne.org/articles/10.5802/aif.1990/) for the gluing obstruction.

Two more types force a rational double cover. For the partition into coprime factors of the real Weil polynomial, the complementary abelian subvarieties meet in a group scheme killed by 2. This follows by evaluating the integral polynomial identity for reduced resultant 2 on the intersection. The automorphism acting by +1 on one factor and −1 on the other then descends to the Jacobian and preserves its polarization. Strong Torelli ([Howe–Lauter](https://arxiv.org/abs/1202.6308)) gives a rational involution of the curve with one of the two signs; the quotient genus equals the dimension of its invariant part.

* **(T+23)(T+25)³:** The quotient has genus one or three. Genus three is impossible by Riemann–Hurwitz for a degree-two map from genus four. Thus there would be a double cover of a 191-point elliptic curve. Enumerating nonsingular short Weierstrass equations up to scaling gives exactly three such classes: `y²=x³+5x+b`, `b=37,133,147`. All degree-three line bundles become `3O` by translation since 191 is coprime to 3. Use `A(x)+B(x)y` for a section of `6O`, with degrees at most three and one. Normalize B to `x+b`, `1`, or `0`, allowing both constant twists by absolute scores. In the first two cases inversion on y followed by rescaling negates A, so only half the nonzero leading coefficients need be scanned. If B is constant and the cubic coefficient is zero, infinity has vanishing order at least two as a section, so it is not a reduced branch divisor; if B=0 normalize the required nonzero cubic coefficient to one. The character at O is that of the cubic coefficient. Any smooth cover with 266 points needs score 75, and any smooth cover's absolute score is below 120 by applying the Weil bound to both twists. All logged hits on these three bases are above that range; none can provide 266.
* **(T+25)²(T²+48T+573):** The rational involution has a genus-two quotient in either sign, with 218 or 216 rational points. Enumerate **all** genus-two classes at those two counts. As each has more than 168 points it has a split hyperelliptic fiber; move one to infinity and write a monic sextic. Translate x to kill the coefficient of x⁵. If the coefficient of x⁴ is nonzero, scale it to 1 or the nonsquare 5. If zero, use 0 or 1 for the coefficient of x³ (cubing is invertible in F167). Two independent character scans agree on the high-scoring sextics. Reject repeated roots and quotient by all split-infinity Möbius transformations: choose the image of infinity, then compose with affine normalization. This gives 56 classes with 216 points and two with 218 points. Also retained are four 217-point classes for exploration. All their possible genus-four double covers are checked below. The largest nontrivial value at these counts is 264.

The genus-two cover calculation uses the [previous section-enumeration method](../genus4-f101-interval/mixed177/) with local checks by both power series and norms. For clarity, take the two split infinity points `P_0,P_1`; a degree-one line bundle L can be represented by `D−P_0` where D is the unique noncanonical effective degree-two divisor in its class. For the canonical class use `L=P_1`; its double is noncanonical and has only the nonreduced effective divisor `2P_1`. For every other class the program enumerates D as two rational points allowing repetition or a degree-two closed point. If the finite part has polynomial u and y≡v modulo u, a section of `2L` is represented by `(A+B y)/u²`. The polynomial conditions at finite points and the order bounds at both infinities form a linear system. Check the full projective nullspace (a line or pencil) and both twists; keeping nonreduced sections merely enlarges the search, and the evaluator uses normalization at their zeros. Values with absolute score equal to the base count cannot come from a genus-four cover by the Weil bound and are not included in the nontrivial maximum. The eight bases with the required Weil polynomials were also checked with a second rational fiber moved to infinity. They are identified by `#Jac(F167)=36861` for the 216-point quotient and 37249 for the 218-point quotient (one more than the logged class count).

This leaves only the repeated quadratic type. In that case the Jacobian would be isogenous to the square of a simple ordinary abelian surface, and the preceding resultant argument does not produce a quotient. The CM order of the simple surface is the maximal order: over `Q(√5)`, the discriminant of `π²−uπ+167` for `u=(−49+√5)/2` is `(−133−49√5)/2`, whose norm is `7²·29`. The prime 7 is inert in the real quadratic field and 29 splits, so the relative discriminant ideal is squarefree. This identifies a narrower arithmetic target, not a nonexistence proof.

## Replay

Python 3 with SymPy is used for the polynomial search; independent.py only requires the standard library. Native vector programs use AVX-512BW; the alternate scanners are portable C++17 (OpenMP optional).

```sh
python3 independent.py
python3 witness265.py
python3 enumerate.py | diff - types.txt
python3 curves.py
c++ -O3 -march=native -fopenmp -std=c++17 biell167.cpp -o biell167
for b in 37 133 147; do ./biell167 5 "$b" 0 169 75 > "b-5-$b.log"; done
./biell167 5 126 0 169 72 > b-5-126.log
c++ -O3 -march=native -fopenmp -std=c++17 g2scan.cpp -o g2scan
c++ -O3 -march=native -fopenmp -std=c++17 g2plain.cpp -o g2plain
for a in 0 1 5; do
  ./g2scan "$a" 46 > "g2-$a.log"
  ./g2plain "$a" > "g2p-$a.log"
  diff <(sort "g2-$a.log") <(sort "g2p-$a.log")
done
python3 g2dedup.py | diff - g2bases.txt
c++ -O3 -std=c++17 cover.cpp -o cover
grep -E ' (216|217|218)$' g2bases.txt | ./cover | LC_ALL=C sort | diff - cover-summaries.txt
./cover alt < core.txt | LC_ALL=C sort | diff - cover-alternate.txt
```

The result is computer-assisted and has not been externally peer reviewed.
