# The exact maximum for cyclic cubic elliptic covers of genus seven over F25 is 84

A smooth projective geometrically connected genus-seven curve over F25 that admits an F25-defined cyclic degree-three map to an elliptic curve has at most **84** F25-points. The bound is attained by an explicit curve below. This is a computer-assisted result for this family, not a claim that every genus-seven curve has at most 84 points. In particular the [unrestricted 84–86 range](../genus7-f25-87-exclusion/) is unchanged.

84 points in genus seven were already known; see [manYPoints](https://manypoints.org/Details.aspx?g=7&q=25) and [Garcia, Example 3.4](https://emis.de/ft/47196). We give the sharp upper bound for the stated cover family and a direct witness, without a priority claim for the equation or the upper bound.

## Coverage of the search

Work over k = F25, which contains the third roots of unity. For an elliptic base E with identity O, Kummer theory writes the extension as z³ = f in k(E). Since 3 is prime to the characteristic, a place with valuation of f not divisible by 3 is totally tamely ramified. Riemann–Hurwitz therefore gives total geometric branch degree 6. Let A and B be the reduced, disjoint effective divisors of places where the valuations are +1 and −1 modulo 3. Then div(f) = A − B + 3D for a rational divisor D. The degrees of A and B sum to six and are equal modulo 3, so the only pairs are (6,0), (0,6), and (3,3). Replacing f by its inverse swaps the first two.

Every elliptic curve over k has a short Weierstrass model y² = x³ + a x + b. To enumerate isomorphism classes, discard pairs with 4a³ + 27b² = 0 and identify pairs related by (a,b) → (u⁴a,u⁶b), for u in k*. This gives 56 classes. A degree-three map has at most three rational points over each rational base point. Only bases with at least 29 points can exceed 84; there are 19 such classes. Weil gives at most 96 points for genus seven. The code investigates all scores 85 through 96; higher provisional scores are not valid genus-seven covers.

### Six branch points with one orientation

Here D has degree −2. Write −D up to rational linear equivalence as O + P, using the usual identification Pic²(E) ≅ E. Changing the representative changes f only by multiplication by a cube, after identifying its section and allowing scalar twists. Translation by a base point changes the degree-two class by twice a rational point, so only representatives of E(k)/2E(k) are needed.

Enumerate every projective nonzero element of H⁰(E, 3O + 3P) and all three cubic scalar twists. If P=O a basis is 1,x,y,x²,xy,x³. Otherwise let g = (y + y(P))/(x − x(P)); it has simple poles at O and P, including when P has order two. A basis is 1,x,y,g,g²,g³, by the successive pole orders at P and then at O, and dimension six by Riemann–Roch. There are (25⁶−1)/24 = 10,172,526 sections per class. A true cover has reduced zero divisor as a section of this bundle. The census allows non-reduced zeros initially and discards every candidate in the target range: in this branch, every such candidate is the cube of a section of H⁰(E,O+P), up to scalar twist. Those cubes are tested directly in the displayed bases, using 1,x at P=O and 1,g otherwise. Such scores are not legitimate branch counts.

### Three branch points of each orientation

Write A ∼ 2O+P, B ∼ 2O+R, and D ∼ Q−O. The class equation is R = P+3Q. Translating by a base point changes P and R by a common multiple of three while leaving the degree-zero class Q unchanged, so it is sufficient to enumerate P modulo 3E(k), and every Q in E(k), including the 3-torsion. Enumerate all sections s_A and s_B in the two corresponding degree-three spaces, each of projective size 651. At P=O use basis 1,x,y; otherwise use 1,x,g. The same argument at R gives its basis. The ratio s_A/s_B needs a class correction: multiply by
`phi(Q,Q) phi(2Q,Q) phi(P,3Q)`.
Here phi(U,V) is the chord/tangent line divided by the vertical line at U+V; for vertical chords and identities use their limiting cases. Its divisor is U+V−(U+V as a group point)−O. Thus the correction has divisor P−R+3Q−3O, and the resulting f has the required divisor. All scalar twists are tested.

Pairs with a shared rational zero or equal effective divisors are inadmissible; a pair sharing a nonrational zero can be overincluded harmlessly. In the target range every pair has a repeated rational zero in at least one section, certified by the vanishing of the first two coefficients in a local section frame. No test for nonrational multiple zeros is necessary to make the exclusion sound.

### Local count and checks

At O use local parameter t=−x/y (leading terms x=t⁻² and y=−t⁻³). At finite points with y≠0 use t=x−x₀; at points with y=0 use t=y. The curve equation determines the local coefficients used by the code. For example, at a point where y≠0 the first derivative in t is (3x²+a)/(2y). At P the leading coefficient of g in the t⁻¹ term is 2y(P) when y(P)≠0, and 3x(P)²+a otherwise. For the mixed case, the program checks the correction valuations at *every* rational point against the explicit divisor in addition to computing their leading coefficients.

For a valid reduced branch divisor, each rational branch point contributes one. All other rational points contribute three or zero according as the nonzero leading unit of f is a cube or not. Locally adjusting for a pole of order a multiple of three does not change this rule. Each displayed provisional score applies that formula under the assumption the branch divisor is genuine; ineligible objects are used only as supersets to count and eliminate candidates.

## An 84-point witness

Set k = F5(θ) with θ²=2. On y²=x³+1 take
`z³ = 3y² + θy + 3`.
The smooth projective model of this function field is geometrically connected: the quadratic on the right has distinct roots, neither ±1, and above each root y₀ the base equation has three distinct geometric solutions x³=y₀²−1. Since x≠0 there, y−y₀ is a local parameter, so the six zeros are simple. The pole at O has order six and does not ramify. Riemann–Hurwitz gives genus seven. Direct enumeration of the finite triples gives 27 split base points and eight with no lift; at O the leading coefficient 3 is a cube and there are three rational lifts. Total: 84.

## Replay

Run `bash replay.sh` with a C++20 compiler and Python 3. The two builds enumerate the models and section counts in different concrete field presentations (θ²=2 and θ²=3), agree after aggregating away labels, and assert that every high score is invalid. This is a cross-check of the shared algorithm, not an independent proof architecture. The Python witness uses direct triple enumeration, separate from the census. See `results.txt` for the checked totals.
