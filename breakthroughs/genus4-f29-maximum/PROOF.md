# Proof of N₂₉(4) = 67

Write q=29. Curves are smooth, projective and geometrically connected. Howe's Table 1 gives 67≤N_q(4)≤68; the published lower witness is checked by `weil_and_witness.py`. Below we exclude exactly 68.

## 1. The six possibilities

For a real Weil polynomial h(T)=∏(T−tᵢ), the tᵢ are real in [−2√29,2√29] and their sum is 30−68=−38. Set zᵢ=tᵢ+11; the zᵢ are positive and sum to 6. The elementary symmetric functions satisfy e₂≤13.5, e₃≤13.5, e₄≤5.0625 by Maclaurin. The upper endpoint for each zᵢ is automatic from the sum. Enumerating the integer coefficients in these bounds and isolating the real roots with rational intervals yields these six forms:

| Real Weil polynomial | Reduction |
|---|---|
| (T+10)²(T²+18T+78) | Quadratic cover of a genus-two curve of real polynomial (T+10)² or T²+18T+78 |
| (T²+19T+89)² | Quadratic cover of a genus-two curve of real polynomial T²+19T+89, by §2 |
| (T+10)²(T²+18T+79) | Impossible (gluing exponent 1) |
| (T+9)(T+10)(T²+19T+89) | Impossible (gluing exponent 1) |
| (T+8)(T+10)³ | Quadratic cover of an elliptic curve of trace −8 |
| (T+9)²(T+10)² | Impossible (gluing exponent 1) |

For the first, third, fifth and sixth rows compute the reduced resultant between the two distinct squarefree factors (2, 1, 2, 1, in that order). In the fourth row separate T+9; the other two factors each take value ±1 at −9. Apply Howe–Lauter Lemma 2.10 and Theorem 2.2 of [New methods for bounding the number of points on curves over finite fields](https://arxiv.org/abs/1202.6308). In the fifth row a degree-two map onto a genus-three curve is impossible by Riemann–Hurwitz. Only the 38-point elliptic bases are needed; the replay also tests the 40-point class.

## 2. Hermitian certificate for the square case

Let w²=w+1, F=Q(w), t=−9−w, and K=F(π), π²−tπ+29=0. Then t has minimal polynomial T²+19T+89; the reciprocal quartic is X⁴+19X³+147X²+551X+841. It is irreducible (the quadratic over F is totally imaginary and t generates F); 29 does not divide 147, so the isogeny class is ordinary. Its real quadratic subfield has discriminant 5 and O_F=Z[w]. The relative basis (1,π) has relative discriminant t²−116=−34+19w of norm 149. This relative discriminant ideal has prime norm, hence is squarefree and the order O_F[π]=Z[π,29/π] is already maximal. The absolute discriminant is 3725. By Minkowski's bound every ideal class contains an integral ideal of norm <10. At 2 and 3 the base quadratic is irreducible; π²+(9+w)π+29 has no root in F₄ or F₉ respectively. At 5 the base root is 3 and the quadratic has no root in F₅. The prime 7 is inert in F. There is therefore no prime ideal of norm ≤9; class number is one. Nonexistence of the stated finite-field roots is replayed by `cm.py`.

As in §6 of Howe's [genus-four paper](https://arxiv.org/abs/1108.5393), Deligne's ordinary equivalence makes the module of any putative Jacobian a rank-two torsion-free module over this maximal order, hence free. Thus the abelian variety is A² with End(A)=O_K. The simple surface A has a principal polarization because K/F ramifies at the prime above 149 (Howe's cited principal-polarization criterion, Corollary 11.4). As in loc. cit., using the product polarization as reference identifies principal polarizations on A² with positive definite unimodular Hermitian matrices over O_K.

Here is the finite bound ensuring coverage, independent of the search that found the witnesses. The lattice Z⁸ with quadratic function Tr_F/Q(v*Hv) has real Gram determinant (3725/16)²: at each complex embedding det Hᵢ contributes (det Hᵢ)², their product is one, and the embedded O_K has covolume √3725/4. The dimension-eight Hermite constant is 2, so there is a nonzero vector with trace at most 2(3725/16)^(1/4)<8. Its integral trace is ≤7 and its norm from F is ≤12. Take instead a vector minimizing this latter positive integer. It is primitive because a common nonunit divisor would reduce its norm, and over the PID it extends to a basis. Write a for its diagonal entry. The totally positive units of Z[w] are powers of w² (the golden ratio is the fundamental unit of Q(√5)); first normalize det H to 1 by rescaling the second basis vector by a unit. Inverse powers of w on the two basis vectors preserve determinant 1 and bring the positive embedding ratio of a into [w^−2,w²] (at w=(1+√5)/2). Thus 5a₁²≤Norm(a) for a=a₀+a₁w, the norm is at most 12 and its trace is at most 7. For each such a, change the second basis vector by a multiple of the first to reduce the off-diagonal b modulo (a); then c=(1+b·b̄)/a in O_F is forced. Discard Norm(c)<Norm(a).

The exact checker enumerates 45 resulting triples. One has unit a and splits orthogonally (impossible for a Jacobian). Thirty-four have certified nonzero vectors of smaller norm and are incompatible with minimality. Ten have an integral reflection: for their certified vector v the matrix I−2v(v*H)/(v*Hv) is integral, H-unitary, squares to identity, and has one positive and one negative eigenspace over K. By strong Torelli the reflection or its negative is induced by an involution of the curve over F₂₉. Either sign has invariant abelian subvariety isogenous to A, so the quotient has genus two and real Weil polynomial T²+19T+89. These certificates require no floating-point comparisons or search for short vectors during verification.

## 3. Exhaustion of elliptic covers

A quadratic cover of genus four of an elliptic curve E branches in a reduced divisor of degree six and is specified by a section of the square of a line bundle of degree three. Multiplication by 3 is invertible on E(F₂₉) for base sizes 38 and 40. Thus translation on E normalizes the bundle to O(3∞). We enumerate short Weierstrass models modulo scaling and coefficients up to nonzero common scalar in the basis (1,x,y,x²,xy,x³) of L(6∞); both scalar square classes are tested. A section with pole order ≤4 would have a multiple zero as a section at infinity. At any rational zero the invariant tangent derivative (2y,3x²+a) must be nonzero. The running fiber defect is nonnegative, permitting early cutoff.

The surviving rational-point candidates undergo a geometric squarefreeness test. Write f=A(x)+B(x)y and E:y²=Q(x). If G=gcd(A,B), then at an unramified x each simple root of G can contribute two simple zeros, provided there is no overlap with the residual norm. Set R=(A²−QB²)/G². The necessary and sufficient conditions on finite zeros are that G and R are squarefree and that G shares no root with RQ. At a ramified x outside G any zero is simple exactly when the norm has a simple root. Neither trace −8 base produces a reduced branch section with 68 points.

## 4. Exhaustion of genus-two covers

The candidate genus-two bases have (N₁,N₂)=(48,790), (49,775), (50,758), using N₂=29²+1+4·29−(t₁+t₂)²+2t₁t₂. These point counts determine the real Weil polynomial. Since each base has >30 points, some rational fiber of its hyperelliptic map has two points. Put it at infinity, make the sextic monic and translate x to remove its x⁵ term. The replay enumerates all 29⁵ such monic sextics and computes both counts, then removes non-squarefree polynomials. Over the quadratic extension use the norm-square criterion; the extension counts do not distinguish the two F₂₉ twists.

For completeness of the orbit step, up to pretranslation and the unique re-centering, a variable change on P¹ can be written as x↦bx or x↦a+b/x with b nonzero. Resetting the leading coefficient can swap which twist is displayed; the code keeps both count signs and picks a representative with the required large positive count. This yields four base models (two with 48, one each with 49 and 50).

For every model D and rational anchor P₀ (one of the two infinities), enumerate all F₂₉-rational effective degree-two divisors E: rational points with repetitions, and Frobenius pairs from D(F₂₉²). Every rational degree-one line bundle is O(E−P₀) for at least one E by Riemann–Roch. Compute L(2E−2P₀) by the following linear equations, and enumerate its projective sections and both square classes. This covers every quadratic cover of D of genus four by the two-branch-point description.

At finite x set U=∏(x−x(P))^(2m_P), counting all finite P in E, so U is a square in F₂₉[x]. Seeking g=(A+B y)/U, impose ord_P(A+By)≥ord_P(U)−2m_P at every rational or geometric point over the roots of U. Multiplying by U allows an even common pole cap Z=deg U+2max(m_∞+,m_∞−); hence deg A≤Z and deg B≤Z−3. At each infinity multiply by t^Z with t=1/x, and require vanishing to order Z−deg U−2m_P+2[P=P₀]. These conditions describe the complete space: a function with no finite poles on the smooth affine hyperelliptic curve lies in F₂₉[x,y]/(y²−Q).

For each section we compute the exact number of rational places of its normalization for both constant twists. The square denominator and even local cap do not affect the character. For odd valuation the point has one rational lift; for even valuation it has zero or two, according to the character of the leading term. No connected candidate reaches 68: the maxima except for counts 2N₁ are at most 66. Counts 2N₁ cannot equal 68 and are irrelevant (in particular disconnected cases need not be tested for geometric connectedness). This excludes the remaining cases.

This is a computer-assisted proof with public source and certificates. It has not received external peer review.
