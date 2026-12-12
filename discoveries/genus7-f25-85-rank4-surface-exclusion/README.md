# Two rank-four Weil types cannot give 85 points over F25

This computer-assisted exclusion leaves nine 85-point candidate Weil types in the Research1 census. The unrestricted genus-seven maximum over F25 is still **84 or 85**. The result is AI-assisted and has not been externally peer reviewed.

## Statement

Use the shifted real Weil variable \(x=F+V+10\). Neither
\[
 x^4(x-6)(x-3)(x-2),\qquad x^4(x-4)(x^2-7x+9)
\]
is the shifted real Weil polynomial of a smooth genus-seven curve. Both would give 85 points over F25; they require respectively 447 and 449 over F625. Indeed the unshifted real traces are the roots minus 10, and the second-extension traces are their squares minus 50.

## From the Jacobian to a surface

The maximal fourfold factor \(A\) has scalar Frobenius \(-5\). Let \(B\) be the complementary factor, whose shifted polynomial has constant coefficient of absolute value 36. The gluing kernel on \(A\) is killed by \(x\) and by \(F+5\); the respective complementary degrees are 36 and \(5^3\cdot36\). Thus the restricted polarization determinant is 1, 2, 3 or 6, as its square divides 36. The principal case splits the Jacobian. The determinant-two case gives a sign involution by the [Howe–Lauter argument](https://aif.centre-mersenne.org/articles/10.5802/aif.1990/). A double cover of the genus-three quotient would be ramified, with restricted pullback determinant \(2^3\), not 2; the genus-four quotient would be unramified, contrary to the odd point count. In the latter assertion the double cover is étale, so every rational fiber contributes zero or two points.

For determinant three or six, quotient by a maximal isotropic subgroup, a line at each prime dividing the determinant, to obtain a principal class. Scalar Frobenius preserves these lines. The original module is one marked hyperplane at each such split prime under Morita equivalence. The [certified rank-four principal census](../genus7-f25-88-exclusion/) has eight classes. There are 3,280 markings per class at 3, and 255 × 3,280 at 2 and 3 together.

The checker enumerates exact short vectors up to map degree four. A degree ≤2 map to the maximal elliptic curve, which has only 36 rational points, cannot account for 85 points. For a pair of independent maps of degrees three or four, a positive matrix determinant ≤5 implies that the image has arithmetic genus ≤6 if the pair is birational. Unequal degrees 3 and 4 are coprime. A same-degree pair factoring through a map of that same degree cannot have positive determinant, since the intermediate curve is elliptic. For (4,4), a possible common factor of degree two would make every Hermitian trace pairing even. The checker uses only pairs for which this obstruction has been excluded.

**Determinant three:** 1,548 marks survive the degree ≤2 test; every one has a genus-at-most-six birational pair.

**Determinant six:** 900,312 marks survive both tests. Each has a determinant-six pair of degrees (3,3) or (3,4). In the surface coordinates ordered so that the degree-three map is projection to the second factor, the matrix is \(\begin{pmatrix}m&-c\\-\bar c&n\end{pmatrix}\), where \(m,n\) are the respective degrees of the second and first projections. The image is birational and has arithmetic genus seven; it must therefore be smooth. The cross-term norms are 3 and 6, respectively. The replay independently enumerates every norm-3 and norm-6 element in the integral endomorphism order and partitions them into orbits under multiplication by a unit on each side, **without identifying an element with its conjugate**. This gives two classes for (3,3) and four for (3,4).

## Exact surface checks

The preceding [rank-three certificate](../genus7-f25-85-rank3-surface-exclusion/) already tests both norm-three classes and two norm-six classes against 447 and 449. We test the two remaining norm-six classes with coordinates \((-3,-2,-1,2)\) and \((-2,-3,-1,3)\) in the same integral basis. For each class the quotient of rational Picard twists by rational translation has 36 elements; diagonal units give 20 representatives. We reconstruct each six-dimensional section space by restriction to the opposite graph in two disjoint F625 samples. Two independent projective traversals use the degree-three and degree-four rational fiber caps and count F625 points for every retained section. The traversals agree: 34,452 sections pass the first cap with 85 rational points; 33,948 pass both caps. Neither 447 nor 449 occurs. The check allows singular sections and fiber components in intermediate lists if they pass the numerical filters; retaining extra forms does not omit a smooth geometric candidate.

## Reproduce

Run `bash replay.sh` from this directory with Python 3 + SymPy, curl, Bash, and a C++20 compiler with OpenMP and AVX2. Set `OMP_NUM_THREADS` to choose worker count. The replay pins the prior principal/Morita helpers and the surface arithmetic to public commits. It reproduces the 16 census rows with two choices of local Morita idempotents, then checks both traversals of the 40 new twist representatives. For the original four surface classes, run the linked rank-three replay, which also checks the two F625 targets here.
