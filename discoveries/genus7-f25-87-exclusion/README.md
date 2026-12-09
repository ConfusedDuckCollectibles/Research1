# No genus-seven curve over F25 has 87 rational points

The maximum **now lies between 84 and 86**: $84\leq N_{25}(7)\leq86$. This work rules out 87. It does not decide whether 85 or 86 is attainable. The [preceding exclusion of 88](../genus7-f25-88-exclusion/) handles the higher endpoint. This is an independently replayable, AI-assisted proof, not externally peer reviewed.

## Finite list and gluing

Use the shifted real Weil variable $x$, so that a root $x$ corresponds to trace $x-10$. The Weil–Serre bound for genus seven is 96, so 87 points means total defect 9. Two implementations enumerate **449** candidate polynomials. The Maclaurin coefficient bounds and nonnegative closed-point counts are the same as in the preceding proof. `defect8.py` uses SymPy's exact squarefree and real-root counting routines, whereas `fast.py` uses an integer pseudo-remainder Sturm chain. The latter strips roots at 0 and 20; the last nonzero remainder is a scalar multiple of the gcd with the derivative, so the number of distinct interior roots equals the degree minus the degree of that gcd exactly when all remaining roots are real in the interval. Both implementations subsequently verify closed-point counts through degree six.

For each candidate and each partition of its distinct real factors, `sieve87.py` computes the reduced resultant of the squarefree polynomials by Bézout denominators. Use the [Howe–Lauter gluing constraints](https://arxiv.org/abs/1202.6308): resultant one gives a product polarization, and a multiplicity-one elliptic factor gives a curve map whose degree divides the reduced resultant. Resultant two gives a polarized sign involution. By Torelli the quotient is one of the two factors. Its genus $h$ determines branch degree $16-4h$ by Riemann–Hurwitz. In genus four the cover is étale, and its rational-point count is even, so it cannot yield 87. For the other quotient possibilities the sieve matches closed-point counts: at degree $j$ the upstairs count is $2S_j+R_j+I_{j/2}$, with the last term zero for odd $j$. Here $S_j,R_j,I_j$ are split, ramified and inert places of degree $j$ downstairs. They sum to the known downstairs count, and the sum of $jR_j$ cannot exceed the branch degree. The recursion allows unused branch degree above its cutoff; it never excludes a cover merely for leaving some branch unaccounted for.

For the maximal factor $A$ of dimension $a$, let $B(x)$ be the complementary shifted real Weil polynomial. The common restriction kernel has order $d^2$, where $d^2\mid |B(0)|$ and each prime in $d$ divides the reduced resultant. This uses the prime-to-5 bound and the Dieudonné $F+V$ argument in the [88-point proof](../genus7-f25-88-exclusion/#weil-and-gluing-sieve). That proof also gives these cases used here: determinant 2 gives a sign involution; a two-dimensional restriction of type $(1,d)$ gives a birational image of arithmetic genus $1+d$ in the dual surface; and the maximal rank-four determinant-three class cannot occur in genus seven.

After these filters, the remaining list is completely described by the following table. Each row represents $x^aB(x)$.

| $a$ | $B(x)$ | $d$ |
| ---: | --- | ---: |
| 5 | $x^2-9x+16$ | 4 |
| 4 | $(x-2)(x^2-7x+8)$ | 4 |
| 4 | $x^3-9x^2+23x-16$ | 4 |
| 4 | $(x-4)^2(x-1)$ | 4 |
| 3 | $(x-1)^2(x^2-7x+9)$ | 3 |
| 3 | $x^4-9x^3+26x^2-28x+9$ | 3 |
| 3 | $(x-3)(x^3-6x^2+9x-3)$ | 3 |
| 3 | $(x-4)(x-2)^2(x-1)$ | 4 |

## Determinant four: the type with exponent two

If the kernel is killed by 2, either sign of the gluing on $A$ descends to a polarized involution. One of the two signs is induced by a curve involution. For its quotient of genus $h$, pullback multiplies the principal polarization by two and has kernel order $k=1$ if ramified or $k=2$ if étale. Hence the determinant of the restriction on the image equals $2^h/k$; both complementary restrictions have the same determinant. For $d=4$, the only genus-seven option is $h=2$ with ramification: the other candidate, an étale cover of a genus-three curve, would give genus five. The only dimension-two side in the determinant-four rows is the complement of the rank-five maximal factor, with 37 points. A degree-two cover of it has at most 74. This excludes every exponent-two row.

In that same rank-five row, the other type restricts to $(1,4)$ on the complementary surface. Its birational image has arithmetic genus 5, too small. It remains to exclude maximal ranks three and four with type $(1,\ldots,1,4)$ and maximal rank three with type $(1,1,3)$.

## Quaternionic checks for the remaining types

The maximal factor is superspecial and its scalar Frobenius is −5. All the geometric maps between these maximal forms descend to F25, so the positive hermitian lattice description over the discriminant-5 maximal order applies. We use the eight principal rank-four lattices certified by exact isometry counts and the mass formula in the [previous certificate](../genus7-f25-88-exclusion/#maximal-factor-of-dimension-four-determinant-3). Their trace Gram matrices, order actions, automorphism counts and completeness are reused, not inferred from new search convergence.

A rank-three principal lattice becomes a rank-four principal lattice after appending the standard norm-one line. In any integral hermitian lattice, a norm-one line splits off. Distinct norm-one lines are orthogonal: otherwise Cauchy–Schwarz and integrality force the cross term to have norm one, with equality forcing the same line. Permuting different such orthogonal lines gives an isometry. It therefore suffices to take the complement of one norm-one vector in each principal rank-four lattice containing one. Exactly classes 0, 2 and 5 have one in the prior certificate; this obtains every needed rank-three representative.

Write $m=3$ or $4$. For a kernel of type $(\mathbb Z/m)^2$, quotienting by a cyclic isotropic subgroup of order $m$ gives a principal lattice. All such subgroups descend because Frobenius is scalar. At the split prime the image of the original lattice in the principal one has index $m^2$ and quotient of type $(\mathbb Z/m)^2$. Under $\mathcal O/m\mathcal O\simeq M_2(\mathbb Z/m)$, it is a Morita hyperplane: both columns lie in the kernel of the same primitive linear form on $(\mathbb Z/m)^{2a}$. Conversely, enumerating all of these hyperplanes gives a superset of the possibilities needed. For rank three use the ambient rank four and require the hyperplane to contain the split norm-one line; test vectors in its orthogonal complement only. `mod4.py` constructs two distinct matrix presentations modulo 4 directly from the order relations. Each gives the same census.

| Maximal rank | $m$ | Hyperplanes tested | Contain norm 1 or 2 | Otherwise contain an obstructing norm-3 pair |
| ---: | ---: | ---: | ---: | ---: |
| 3 | 3 | 1,092 | 1,092 | 0 |
| 3 | 4 | 6,048 | 5,670 | 378 |
| 4 | 4 | 261,120 | 216,648 | 44,472 |

A norm-one or norm-two vector gives a map of that degree to the maximal elliptic curve, which has 36 points. Otherwise the enumerator finds two norm-three vectors with cross-term norm between 4 and 8. They are independent since the determinant of their hermitian Gram matrix is positive. The two elliptic maps give a birational image on the elliptic square: if both factored through a generic degree-three map onto the normalization, each projection from that normalization to the elliptic curve would have degree one, contradicting independence. Adjunction gives arithmetic genus $1+9-\operatorname{Norm}(\text{cross term})\leq6$. This excludes genus seven. The finite checker finds no unclassified hyperplane.

## Verification

From a checkout, run `sh replay.sh` here with Python 3, SymPy, and a C++20 compiler with OpenMP. It regenerates the exact sieve, rechecks the principal rank-four certificate, and verifies the new hyperplane census in both mod-4 presentations. `sh replay.sh --full` also reruns the independent polynomial enumeration and compares the full lists byte-for-byte. [Sieve output](sieve.out) and [hyperplane counts](morequat.out) are included.
