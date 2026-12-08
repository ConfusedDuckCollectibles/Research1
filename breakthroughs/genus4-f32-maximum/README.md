# The genus-four maximum over F₃₂ is 71

**Computer-assisted theorem, not externally peer reviewed.** Every smooth, projective, geometrically connected genus-four curve over the 32-element field has at most 71 rational points, and 71 occurs. This closes the last unresolved entry in [Howe's 2012 table of genus-four maxima for prime powers below 100](https://arxiv.org/abs/1108.5393), together with the earlier resolutions for [19](../../discoveries/genus4-f19-maximum/), [29](../genus4-f29-maximum/), [61](../genus4-f61-maximum/), [89](../genus4-f89-maximum/), and the [existing determination for 49](https://manypoints.org/Details.aspx?g=4&q=49). The global problem for larger fields and genera remains open.

The [published range](https://manypoints.org/Details.aspx?g=4&q=32) was 71–72. Section 7.4 of [Howe–Lauter](https://arxiv.org/abs/1202.6308) shows three facts we use: 72 is an upper bound, a 72-point curve must have real Weil polynomial `(T+11)^2(T^2+17T+71)`, and a genus-four double cover of the trace −11 elliptic curve has at most 71 points. They also give an explicit 71-point curve, rechecked by [witness.py](witness.py).

## The missing reduction: an elliptic cubic cover

Let J be the Jacobian of a hypothetical 72-point curve C and let A and B be its complementary abelian subvarieties associated with the two coprime real Weil factors. Thus A is isogenous to E², where E has trace −11, and B is the surface with real Weil polynomial `T²+17T+71`. These subvarieties are orthogonal for the Jacobian polarization: Frobenius plus Verschiebung is Rosati-self-adjoint and its relatively prime factors separate them. Equivalently, B is the connected kernel of J → A∨ obtained by restricting the principal polarization to A. The kernel of the restriction λ_A to A is therefore A ∩ B, as a finite group scheme.

Write α for Frobenius plus Verschiebung. The intersection lies in B[α+11], since α = −11 on A. On B the endomorphism α+11 has degree 25: its eigenvalues are the roots of `T²−5T+5`, each with multiplicity two. Thus deg λ_A divides 25. This argument bounds the kernel using a degree-25 endomorphism, not the larger full group B[5].

The ordinary elliptic isogeny class has Frobenius discriminant −7, hence the maximal order R = Z[(1+√−7)/2], of class number one. In [Deligne's lattice description](https://arxiv.org/abs/1202.6308), stable lattices in the E² isogeny category are R-modules because Frobenius itself generates R. Torsion-free rank-two modules are free here, so A is isomorphic over the base field to E². With respect to the product principal polarization, λ_A is given by a positive definite Hermitian form H over R with positive integer determinant and degree (det H)². Hence det H ≤ 5.

Choose a shortest nonzero vector of Hermitian norm a. It extends to an R-basis: a nonunit common divisor would give a shorter vector, and R is a PID. In this basis let H have diagonal a,b and off-diagonal c. A shift of the second basis vector by an R multiple of the first reduces c/a modulo R to squared complex norm at most 4/7. For the lattice R in C, this is the square of the circumradius of the triangle with vertices 0, 1, (1+√−7)/2; translates of that triangle and its reflection tile C. As b ≥ a, det H = ab − |c|² ≥ 3a²/7. Thus a ≤ 3.

The vector gives a morphism E → A → J with induced polarization a times the principal polarization of E. Its polarized adjoint J → E composed with an Abel–Jacobi map C → J gives a degree-a morphism C → E: the pullback followed by pushforward on E is multiplication by a. An Abel–Jacobi base point exists because C has rational points. Degree one is impossible by genus; degree two is excluded by Howe–Lauter's double-cover bound. It remains to eliminate degree three. The base equation is E: `y²+xy=x³+1`, obtained from Howe–Lauter's equation by shifting y by 1. It has 44 rational points.

## The full degree-three cover space

A map of degree three between the smooth curves is finite flat, separable in characteristic two, and Gorenstein. The [relative binary cubic theorem](https://arxiv.org/abs/0903.0965) (Theorem 3.1, for an arbitrary scheme) gives its rank-two Tschirnhausen bundle V and a cubic section of Sym³(V) ⊗ det(V)⁻¹. Riemann–Roch gives deg V = 3. Below, a point written as a divisor denotes the line bundle of that divisor.

**Unstable V.** The destabilizing line A has degree a ≥ 2 and quotient line D has degree 3−a; these are defined over the base by uniqueness of the destabilizing filtration. The extension splits because H¹(A ⊗ D⁻¹) = 0. The coefficient of Y³ is a section of D² ⊗ A⁻¹, which must be nonzero: otherwise the cubic factors through X and cannot give a geometrically connected smooth cover. The line has degree 6−3a, so a = 2 and A = D². Translate the base to make D = O(O). Then after scaling the entire equation the coefficient of Y³ is 1. A change Y → Y+hX for h ∈ H⁰(O(O)) eliminates the coefficient of XY² (in characteristic two, the new coefficient is the old coefficient plus h). All equations are now
```text
Y³ + g X²Y + f X³ = 0,
f ∈ H⁰(3O) = ⟨1,x,y⟩,   g ∈ H⁰(2O) = ⟨1,x⟩.
```
At O, the regularized values are the coefficients of y and x, respectively, while Y³ still has coefficient 1. There are 32⁵ = 33,554,432 tuples; no symmetry pruning is required.

**Stable V.** On an elliptic curve a stable bundle of coprime rank and degree is uniquely determined over the algebraic closure by its determinant ([Atiyah](https://math.berkeley.edu/~nadler/atiyah.classification.pdf)). It has scalar automorphisms and hence only one rational form for a given rational determinant by Hilbert 90. Translations act transitively on the F₃₂-rational degree-three determinants because multiplication by three on E(F₃₂) of order 44 is a bijection. Thus one stable bundle suffices.

Let ϕ:E → E be Verschiebung for the displayed equation over F₂, base-changed to F₃₂. Its degree is two, it is étale, and its kernel is generated by Q = (0,1). Write σ for translation by Q. Take V = ϕ_*O(3O). Its pullback is the sum of O(3O) and O(3Q), so it is stable: a subline downstairs of degree ≥ 2 would pull back to one of degree ≥ 4 in this sum. Over this étale cover the binary cubic section is
```text
f X³ + g X²Y + (σ*g) XY² + (σ*f) Y³,
f ∈ H⁰(6O−3Q) = ⟨x²,x³,x(y+1)⟩,   g ∈ H⁰(3O) = ⟨1,x,y⟩.
```
The section is invariant under the deck involution swapping the summands; the determinant sign is +1 in characteristic two. These formulas exhaust the sections by descent. The listed f functions vanish to order at least three at Q and have the required poles at O, and are a basis by Riemann–Roch. All nonzero section vectors up to scalar are checked: (32⁶−1)/31 = 34,636,833.

## Counting fibers and independently replaying the search

At O use local parameter x/y, so the leading regularized values of f and g are the coefficients of x³ and y. At Q use t = y+1. Then x has leading term t² and x(y+1) has leading term t³. Translation sends x to 1/x and y to (y+1)/x² + 1/x + 1, so the transported parameter x(σP)/y(σP) has leading term t at Q. The regularized value of f there is the coefficient of x(y+1); g evaluates normally at Q. The other two cubic coefficients use the same frames at σP. Away from O and Q the divisor frames are trivial.

The étale double cover has 22 split rational fibers (44 rational source points) and 22 inert rational fibers (pairs of source points with P³² = σP, where the exponent denotes coordinate Frobenius). In the split fibers count roots in P¹(F₃₂), including infinity. An inert fiber has descent given by coordinate Frobenius followed by swapping the two coordinates. Neither zero nor infinity is fixed, and the fixed ratios u satisfy u³³ = 1 in F₁₀₂₄. We check all 33 ratios. For both types of fibers an identically zero cubic is inadmissible. No smoothness screening of the other candidates is needed for this exclusion: if any smooth cover had 72 points its exact model would be included. Models with more points in the logs need not be smooth or connected.

The two implementations use reciprocal F₃₂ moduli, different point-enumeration algorithms, opposite projective pivots, independent root-table generation, and different fiber order. They agree on the full histograms:

| Family | Checked | Rejected for an identically zero rational fiber | 72 points |
|---|---:|---:|---:|
| Stable | 34,636,833 | 1,452 | 0 |
| Unstable | 33,554,432 | 0 | 0 |

To replay with a C++17 compiler and Python 3:
```sh
g++ -O3 -std=c++17 scan.cpp -o scan
g++ -O3 -std=c++17 replay.cpp -o replay
./scan 2>scan.log
./replay >replay.log
python3 check.py scan.log replay.log
python3 witness.py
```
The [first log](scan-results.txt) and [second log](replay-results.txt) are included. This extends Howe–Lauter's reduction and double-cover computation; it does not claim priority over unpublished work. AI-assisted proof development and implementations; no external review.
