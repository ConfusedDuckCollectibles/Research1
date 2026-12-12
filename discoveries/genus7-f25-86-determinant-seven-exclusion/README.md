# The determinant-seven branches of the 86-point genus-seven case are empty

**A genus-seven curve over F25 with 86 points cannot have a birational image in the four ordinary determinant-seven classes below.** Applying this to the remaining type-A Jacobian candidates reduces the earlier **2,779** unresolved marked lattice complements to **51**, each now assigned a determinant-eight surface. These are marked complements, not distinct curves. The unrestricted range remains **84–86**.

This is a computer-assisted, AI-assisted argument, not externally peer reviewed. It builds on the [type-B exclusion](../genus7-f25-86-type-b-exclusion/) and the [ordinary determinant-six test](../genus7-f25-86-ordinary-surface-exclusion/). [manYPoints](https://manypoints.org/Details.aspx?g=7&q=25) gives the 84-point construction.

## Identify the remaining classes

We use the same Schiemann rank-seven Hermitian census over O = Z[w], w²−w+5 = 0, and norm-three markings as the determinant-six test. The two elliptic factors of a possible type-A Jacobian have traces −9 (ordinary) and −6. The genus-seven curve maps to the ordinary curve E with degree equal to a norm in the marked complement. A pair of maps with Hermitian matrix M has image of arithmetic genus 1+det(M) when birational onto the image, and the image has polarization matrix adj(M). A generic degree e onto the image must divide both diagonal entries and the cross term, hence e² divides det(M). This excludes nonbirationality for determinants six and seven; for determinant eight the replay checks that the selected matrix is not divisible by two.

The two orientations search vectors through norm nine, certify the shell counts through norm four and the real Gram determinants, and agree on per-class marked counts by selected determinant:

| Outcome | Marked complements |
| --- | ---: |
| Map of degree at most two to the 35-point E | 26,973 |
| Birational pair, determinant at most five | 13,790 |
| Determinant six, previously excluded surface | 1,382 |
| Determinant seven, excluded here | 1,177 |
| Determinant eight, open | 51 |
| **Total** | **43,373** |

The selected determinant-seven matrices, after changing signs and allowing either cross-term conjugate, have diagonals (3,4) and cross term w or conjugate(w), or diagonals (5,6) and cross term 1+2w or conjugate(1+2w). All 1,382 selected determinant-six matrices are the same class already checked. The small binary certificate is not needed to validate the selected pairs; it independently shows why a new determinant-six class cannot appear: with shortest norm m≥3, the real trace lattice has determinant 19²d², so the four-dimensional Hermite bound gives 2m²≤19d. The shortest vector is primitive over this PID. Completing it to a basis and reducing the cross term modulo mO gives 19 Norm(c)≤25m², because a fundamental parallelogram of O is the union of two triangles of circumradius squared 25/19. Then b≤floor((19d+25m²)/(19m)), and the complete square m H(x,y)=Norm(mx+cy)+d Norm(y) certifies the binary list in `binary.py`.

## Exhaust the divisor systems

Let E: y²=x³+3x+2, over F5 with trace +1; w is fifth-power Frobenius and E(F25) has order 35. On E×E let V mean P=0, H mean Q=0 and G_v mean P=v(Q). The adjugate class with small diagonals is represented by `3V+G_v−2H` for v=w or 1−w. The other two classes are `4V+G_w+G_(1+w)−7H` and its conjugate-endomorphism version. Adding the negative companion graph for each graph in the class gives the envelopes 5V+8H and 8V+17H. Indeed each graph pair is equivalent to 2V+2deg(v)H by the function x(P)−x(v(Q)), since the sum of the geometric points in the odd-order kernel is zero, with inseparable multiplicities included.

The polarization kernel is killed by seven. On E(F25)[7] the matrix has rank one, since each diagonal is nonzero modulo seven, and at five it is invertible. Accordingly the image of the polarization on rational points has index seven, and the translates of twists by (0,T), T in E(F25)[7], cover all rational line-bundle classes. Neither coordinate axis is its image on the 7-primary subgroup because its columns have nonzero entries in both coordinates. Inversion pairs opposite twists, so four twists per matrix suffice. For a nonzero T, the second envelope basis replaces nO by (n−1)O+T and adds (y+y(T))/(x−x(T)) to the basis for (n−1)O.

Two disjoint sets of more than 73 F625 points on each companion give identical seven-dimensional section spaces: the envelope restricted to any companion has degree at most 73, so vanishing on that many distinct points forces it to vanish identically. This removes the companions exactly. Jets are taken after dividing by the leading order of the companion factor. At every rational point the singular-point subspace was also calculated using an independently chosen nonvertical direction and checked against the mixed first-derivative equations.

Each hypothetical integral image has arithmetic genus eight and normalization genus seven, so the total geometric delta invariant is exactly one. Consequently the only geometric singular point is rational. For each numerical class the rational polarization kernel projects nontrivially onto the first factor's E[7], so a translation preserving the line bundle moves the singular point's first coordinate into E[5]. This leaves exactly 175 choices of its location per system. The three singularity conditions leave a four-dimensional section space at each location, and two projective charts give the same outcomes on its 16,276 projective sections.

There are 45,572,800 such section-location incidences across all systems, not necessarily distinct sections. An image whose normalization has 86 points must itself have 85–87 points: a delta-one singularity can have zero, one, or two rational points above it. A curve with 85 points must give two, with 86 must give one, and with 87 must give zero. All 85- and 86-point incidences are rejected by a rational fiber component or multiple rational singularities. Of the 87-point incidences, 450 remain after those screens. The tangent quadratic at their unique rational singularity is reconstructed by evaluating along all transverse slopes and checking agreement with one quadratic. **434 have split tangents and 16 have repeated or zero tangent quadratic; none have a nonsplit node.** A delta-one singularity with no rational normalization point must be a nonsplit ordinary node: any unibranch singularity at a rational point gives one rational normalization point, and two branches with delta one have distinct tangent lines. This excludes all 450 without assuming that they have no further nonrational singularities.

## Reproduce

Run `bash replay.sh` with Python 3 and a C++20 compiler supporting 128-bit integers. It downloads and checks hashes for the public enumeration inputs, checks the two lattice orientations, compares the two section charts and audits the singular and tangent calculations. AVX2 is optional and makes the surface passes much faster. The source classification table is not redistributed. Exact integer and finite-field arithmetic is used throughout.
