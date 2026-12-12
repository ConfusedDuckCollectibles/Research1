# Excluding an ordinary elliptic-surface branch in the 86-point genus-seven problem

**No smooth member of the ordinary determinant-six divisor class described below has 86 rational points over F25.** A finite Hermitian lattice census finds this class in 2,420 of 5,199 marked candidates that survived the preliminary low-degree tests. The other 2,779 marked candidates are not ruled out here. These are marked lattice complements, not counts of distinct curves or isometry classes. The unrestricted genus-seven maximum remains between **84 and 86**.

The earlier [type-B exclusion](../genus7-f25-86-type-b-exclusion/) left only type A for a possible 86-point curve. Type A would have a Jacobian isogenous to E₁⁶ × E₂, where E₁ and E₂ have Frobenius traces −9 and −6. This note gives a different, exact reduction of part of that remaining case. Computer-assisted, AI-assisted, and not externally or peer reviewed.

## From the Jacobian to a finite lattice census

The two real Weil factors differ by 3, so their polarized intersection is killed by 3. The elliptic factor's restriction degree is a square, and cannot be one without splitting the principally polarized Jacobian. It is therefore nine. The complementary ordinary sixfold is isogenous to E₁⁶, with polarization determinant three in the Hermitian description. Here the full endomorphism order is O = Z[w], w²−w+5=0 (discriminant −19 and class number one). Its discriminant module is a one-dimensional F₉-space because 3 is inert. The norm map F₉× → F₃× is onto, so an anti-isometry to the discriminant module of the rank-one lattice ⟨3⟩ produces a unimodular rank-seven overlattice in which the sixfold module is a marked norm-three vector's orthogonal complement. This is the same [ordinary gluing argument](../genus7-f25-86-four-types/) previously applied in rank four.

We start from [Schiemann's 5,225 rank-seven representatives](https://www.math.uni-sb.de/ag/schulze/Hermitian-lattices/D-19/), check the count and mass 160120367/165888, and enumerate each norm-three vector up to sign. Sixteen classes have no such vector in the tabulation. For the other classes the exact trace-form enumeration checks the Gram determinant and reproduces the reported shell counts through norm four. We then test pairs of vectors of norm at most five.

| Marked complements | Number |
| --- | ---: |
| All norm-three vectors up to sign | 43,373 |
| Excluded by a degree-one or degree-two map to E₁ (35 rational points) | 26,973 |
| Excluded by a birational pair with determinant at most five | 11,201 |
| Force the determinant-six ordinary surface tested below | 2,420 |
| Still unexcluded by these tests | 2,779 |

The two exact orientations give the same totals. For a candidate Jacobian a vector's norm is the degree of its map to E₁. For a pair with Gram matrix M, a generic degree e onto the image would divide both degrees and the off-diagonal entry; if a resulting degree is one the maps are dependent. For a birational pair the image divisor has polarization matrix adj(M) and arithmetic genus 1+det(M). Thus a birational determinant at most five cannot have genus-seven normalization. A determinant of six cannot be divisible by e² for any e>1; the image is birational and already has arithmetic genus seven. It is therefore smooth if its normalization is a genus-seven curve.

Every marked determinant-six case counted here has a degree-five pair with off-diagonal entry ±(2w−1), identified by the exact replay. Either sign is equivalent by negating a factor. The numerical divisor class on E₁×E₁ has diagonal entries 5,5 and cross term ±(2w−1). Its polarization kernel is killed by six, whereas E₁(F25) has order 35. Consequently the polarization map is a bijection on the rational points of the surface and its dual: all rational line-bundle twists in this numerical class are translates of **one** system. The amplitudes or coordinates of markings are not used as isomorphism counts.

## Exhausting that one system

Use E₁: y²=x³+3x+2 over F5, with trace +1 over F5 and trace −9 over F25. Mark w as the fifth-power Frobenius. Let V mean P=0, H mean Q=0 and G_v mean P=v(Q) on E₁×E₁. The target class is represented by `3V + G_w + G_(w−1) − 5H`. Its cross term is −(2w−1), and both graph endomorphisms have degree five.

Adding the companion graphs G_−w and G_(1−w) makes an envelope linearly equivalent to `7V + 15H`. For each graph pair, `x(P)−x(v(Q))` gives the equivalence to `2V + 2pr₂*(v⁎O)`. Here `w⁎O=5O` and `(w−1)⁎O∼5O`: the latter is the sum of the five rational points fixed by w, whose group sum is zero. Over F625, each companion has 595 rational points. A section of the envelope restricts to degree 50 on either companion, so vanishing on more than 50 distinct points of each makes it vanish identically there. Exact elimination over F25, using two disjoint sets of F625 points, yields exactly six sections up to linear basis. The resulting target line bundle has one projective space of size **10,172,526** over F25.

For evaluation at a rational point, divide out the companion graphs by taking the leading required local coefficient along the first coordinate. That direction is transverse even to the inseparable graph. The code tests every projective section in two coefficient charts and matches the sorted list of all **712** candidates with exactly 86 points. Each has a rational singularity. The first derivative screen uses two local coefficients; a separate check evaluates exactly along two independent transverse directions, verifies the two evaluation forms are proportional, and finds **two rational singular points in every candidate**. The argument only needs one. This rules out a smooth representative without presupposing anything about nonrational singularities. It does not exhaust the remaining type-A markings.

## Reproduce

Run `bash replay.sh` with Python 3, a C++20 compiler supporting 128-bit integers, and basic Bash tools. The replay downloads the published Hermitian table and the earlier exact-arithmetic helper sources, checks hashes, enumerates the two lattice orientations, then runs both surface charts and the directional verification. AVX2 is optional and accelerates the full point count. The authors' classification table is not redistributed. Expected totals and the checksum of the canonically sorted hit set are included.
