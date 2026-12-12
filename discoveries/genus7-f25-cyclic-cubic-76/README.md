# No 85-point cyclic cubic cover of the maximal elliptic curve over F25

**In the family of genus-seven cyclic cubic covers of the maximal elliptic curve over F25 with point count congruent to 1 modulo 3, the exact maximum is 76.** In particular, an 85-point candidate with a degree-three map to that elliptic curve must have noncyclic monodromy. This does not rule out that candidate or settle the unrestricted 84–85 bound. The proof is AI-assisted and computer-assisted; it has not been externally peer reviewed.

## Why there are only three branch patterns

Write \(E:y^2=x^3+1\) over \(\mathbf F_{25}\). It has 36 rational points. It is the unique maximal elliptic curve up to base-field isomorphism: maximal Frobenius is scalar \([-5]\), so the curve is supersingular, and the Hasse coefficient of a short Weierstrass equation in characteristic five forces the coefficient of \(x\) to vanish. Any geometric isomorphism between maximal forms descends because their respective scalar Frobenius endomorphisms commute with it.

A degree-three cyclic cover in characteristic five is tame, with branch degree six by Riemann–Hurwitz. Every branch place is totally ramified. A rational fiber contributes 3, 1, or 0 rational points (split, ramified, or inert). If the point count is 1 modulo 3, the number of rational branch points is 1 or 4. Accordingly the degrees of the branch places must be \((1,2,3)\), \((1,1,1,1,2)\), or \((1,5)\).

The field contains the cube roots of unity, so write \(z^3=f\). The local branch exponents are 1 or 2. The weighted divisor degree is divisible by 3. Replacing \(f\) by its inverse swaps the exponents, so the sum of the degrees of exponent-2 places may be chosen as 0 or 3. In the middle pattern, the latter choice can use three rational places. In the first pattern it uses the degree-three place. The last pattern has only the all-one option after inversion. Translate a rational exponent-1 branch place to infinity.

## Exact checks

For the first two patterns the code enumerates all 270 degree-two and 5,280 degree-three places of \(E\), or all three-element subsets of the 35 non-infinite rational points. It computes a place's group-sum class using its interpolation line or parabola (a vertical fiber is handled separately). If \(D\) is the weighted branch divisor, the Kummer class must satisfy \([D]\in 3\operatorname{Pic}(E)\). The code checks all nine roots whenever a root exists, then all three constant cube classes. The rational point count uses the cubic character of the leading local coefficient away from branch points. At infinity the local parameter is \(x/y\); at a finite point it is \(x-x_P\), except at 2-torsion, where it is \(y\).

| Branch degrees | Exponent-2 degree | Divisors with a cubic root after the translation | Maximum |
|---|---:|---:|---:|
| 1, 2, 3 | 0 | 158,400 | 76 |
| 1, 2, 3 | 3 | 158,400 | 73 |
| 1, 1, 1, 1, 2 | 0 | 196,350 | 70 |
| 1, 1, 1, 1, 2 | 3 | 196,350 | 76 |

For \((1,5)\), take the cubic-root line bundle of degree two as \(L=O+P\) with \(P\) any of the 36 points, so the section space is \(H^0(E,3O+3P)\). Require a simple section zero at \(O\), normalize its nonzero first coefficient to 1, and enumerate the remaining four field coefficients. Discard any section vanishing at another rational point. Requiring the remaining zero divisor to be one degree-five place is unnecessary for this upper bound: keeping extra sections only enlarges the search. The relaxed maximum is also **76**.

The first enumeration is repeated with a different maximal model and different field-extension constants; one pass packs characters into masks and the other counts them individually. The degree-five branch calculation is also repeated on the alternate model in reverse point order. The check reconstructs the highest-scoring cyclic covers for the first two patterns from the indicated rational functions and directly checks their rational fibers. In particular it certifies that 76 is attained by an actual cover (six distinct geometric branch points with exponents prime to 3), not just a relaxed section score.

## Run it

Run `sh replay.sh` with Python 3 and a C++17 compiler supporting OpenMP. The replay generates every input; no external files are needed. Use `OMP_NUM_THREADS` to choose the worker count.
