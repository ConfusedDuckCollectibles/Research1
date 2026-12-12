# Two more Weil types cannot give 85 points over F25

This computer-assisted proof excludes two candidate Weil polynomials for a smooth genus-seven curve over F25 with 85 rational points. It does **not** settle the unrestricted maximum, which remains 84 or 85. We also give an exact census for four determinant-six divisor classes on the square of the maximal elliptic curve. This is AI-assisted research and has not been externally peer reviewed.

## From Weil factors to two elliptic maps

Let \(x=F_q+V_q+10\). The two shifted real Weil polynomials are
\[
 x^3(x-3)(x-2)(x^2-6x+6),\qquad
 x^3(x-4)(x-3)^2(x-1).
\]
Their degree-two point counts from the Weil polynomials are 459 and 461. The maximal threefold factor has scalar \(F_q=-5\), and the other factor \(B(x)\) satisfies \(|B(0)|=36\). As in the [preceding surface exclusion](../genus7-f25-maximal-genus2-double-covers/), the common intersection is killed by \(x\), so has no 5-part using the degree of \(x\) on \(B\). It is also killed by \(F_q+5\), of complementary degree \(5^4|B(0)|\). The determinant of the maximal factor's Hermitian restriction is therefore 2, 3, or 6: its square divides 36 and trivial gluing would split the Jacobian.

Determinant two gives an exponent-two gluing kernel and hence the [Howe–Lauter involution](https://aif.centre-mersenne.org/articles/10.5802/aif.1990/). Its quotient is either genus three, whose ramified double-cover polarization determinant would be eight, or genus four, whose unramified double-cover point count is even. Neither works. For determinant three or six, choose an isotropic line in the kernel at each prime. Scalar Frobenius makes each line rational, and the quotient is principally polarized. Under the split quaternionic Morita description, the original lattice is the preimage of one hyperplane at each prime. The principal rank-three lattices occur as norm-one complements in the previously certified [principal quaternionic census](../genus7-f25-88-exclusion/).

The checker examines all marks (63 choices at 2, 364 at 3 per principal class). Determinant three alone always yields an elliptic map of degree at most two. Those maps are impossible with 85 points and a 36-point target. For determinant six, the remaining marks after excluding these maps and genus-at-most-six birational pairs number 11,400. Of these, 11,064 have a determinant-six pair of degrees (3,3) or (3,4). The other 336 all have a determinant-seven pair of degrees (3,4). Off-diagonal quaternion elements lie in the four unit orbits tested at determinant six, and one tested orbit at determinant seven. The pair is birational: unequal degrees 3 and 4 are coprime, and two independent degree-three maps cannot both factor through a degree-three cover of an elliptic curve.

## Exact surface tests

Use \(E:y^2=x^3+1\), the 36-point maximal elliptic curve, over \(\mathbf F_{25}\). In its maximal endomorphism order we realize the generators by the cube-root rotation, fifth-power Frobenius, and an explicitly checked degree-two isogeny. For an off-diagonal entry \(c\), we express a reference divisor of matrix \(\left[\begin{smallmatrix}m&-c\\-\bar c&n\end{smallmatrix}\right]\) using the graph \(P=cQ\) and the vertical and horizontal fibers. Adding the opposite graph produces a split envelope with degrees \(m+1,n+\operatorname{Norm}(c)\). This is an equality of line-bundle classes: the rational function \(x(P)-x(cQ)\) gives the two graphs and the doubled fibers, and twice the sum of the points in the kernel of \(c\), with multiplicity, is zero. For each of its rational Picard twists, vanishing on the opposite graph cuts out the desired section space. Two disjoint samples over F625, each longer than the graph restriction degree, independently give the same exact kernel.

- **Determinant six:** a birational image has arithmetic genus seven, so it must be smooth. Translation accounts for a subgroup of size 36 of the 1,296 rational degree-zero twists, and diagonal units leave 70 twist representatives across the four classes. Each space has six sections (vector-space dimension); two exact scans of their projective vectors agree. After both fiber-degree checks, 41,436 marked sections have 85 points over F25. None gives 459 or 461 points over F625.
- **Determinant seven:** translation realizes every rational twist, since seven is coprime to \(\#E(\mathbf F_{25})=36\). The image has arithmetic genus eight and exactly one geometric unit of singularity, necessarily at a rational point. We impose value and first derivative vanishing at each of the 1,296 rational points in turn. On the opposite graph, the equivalent envelope constraints are its first and second coefficients in the transverse coordinate and the mixed coefficient. The two projective traversals each test 21,093,696 marked sections. After the two rational fiber-degree checks, 1,764 marks have 84–86 F25 points. None has the required F625 point count. A split or nonsplit node gives image counts \((84,N_2-1)\) or \((86,N_2-1)\), and a unibranch singularity gives \((85,N_2)\), where \(N_2=459\) or 461.

A transverse first-coefficient evaluation gives the true section value on the opposite graph. The computations also handle points at infinity and affine 2-torsion using their local parameters. Marked section counts include repeats and are not counts of distinct curves.

## Replay

Run `bash replay.sh` with Python 3 and SymPy, Bash, curl and a C++20 compiler with OpenMP on x86 with AVX2. Previous exact quaternionic helpers and the principal table are loaded from a pinned Research1 commit. `OMP_NUM_THREADS` selects the worker count.
