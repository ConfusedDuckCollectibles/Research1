# A Frobenius obstruction at genus five over 𝔽₂₅

**Theorem.** The maximum number N₂₅(5) of 𝔽₂₅-rational points on a smooth projective geometrically integral curve of genus five is 71.

## 1. Bounds and conventions

The [manYPoints entry](https://manypoints.org/Details.aspx?g=5&q=25) records 71 ≤ N₂₅(5) ≤ 72. The lower bound is from [Dose–Lido–Mercuri–Stirpe](https://doi.org/10.1016/j.jalgebra.2023.07.013); the upper bound is from [Howe–Lauter](https://arxiv.org/abs/1202.6308). The entry identifies the real Weil polynomial (t+6)(t+10)⁴ as the case left to exclude at 72. We prove this exclusion in Section 3 and also account directly for all other polynomials at 72 in Section 4.

Let C be a putative genus-five curve with 72 points, J its principally polarized Jacobian, F its 25-power Frobenius, and V its Verschiebung. A real Weil root t_i is α_i+β_i for paired Frobenius roots α_iβ_i=25; t_i is real and −10≤t_i≤10. The count is 26−Σt_i. Let U=F+V+[10] and put u_i=t_i+10. Then the u_i are nonnegative, sum to 4, and are roots of the integer real Weil polynomial shifted by 10. Remove the zero roots, leaving a monic polynomial g(x) in ℤ[x] of degree m, with strictly positive roots. Put d=dim A whenever A denotes the isogeny component corresponding to a specified factor.

## 2. Jacobian facts used in the exclusions

Let A,B be the embedded abelian subvarieties for a partition of the distinct real Weil factors. They are defined over 𝔽₂₅ and have no common simple isogeny factor. They are complementary and polarization-orthogonal: the connected kernel of the restriction J→A^∨ is B, because the composite B→J→A^∨ is zero and has the requisite complementary dimension. In fact that kernel is connected: J→A^∨ is the dual of the inclusion after the principal polarization isomorphism, and its kernel is dual to J/A. Thus Δ=A∩B is the kernel of the polarization restricted to A and to B. The addition isogeny has kernel the graph of minus the identification of these copies of Δ. The order of Δ as a finite group scheme is a square, being the degree of a polarization. If Δ is trivial, the addition isomorphism splits the principal polarization, contradicting the indecomposability of a smooth curve's Jacobian.

Separated polynomials in U annihilate their associated subvarieties (Frobenius is semisimple). Both annihilate Δ, so any integer in their polynomial ideal kills Δ; in particular, resultant 1 is impossible. See Howe–Lauter, Theorem 2.2 and Lemma 2.3. For an elliptic factor E with its canonical polarization, the restricted polarization is multiplication by a positive integer n under E≅E^∨. Hence Δ=E[n]. The adjoint of E→J, composed with the Abel–Jacobi map based at a rational point of C, gives a map f:C→E over 𝔽₂₅ of degree n: f_* is that adjoint, f^* is the inclusion, and f_* f^*=[deg f]. In particular #C≤n·#E. Compare Howe–Lauter, Lemma 4.3.

There is a stronger restriction when B has only t=−10: F_B=[−5] by semisimplicity, so Δ⊂ker(F_A+[5]). When A has no t=−10, this endomorphism is an isogeny, of degree
```text
∏ (α_i+5)(β_i+5) = ∏ (50+5 t_i) = 5^d ∏ u_i
```
over the paired roots on A. Here and below kernel orders count group-scheme length, including inseparable parts. A related use of Frobenius on elliptic torsion appears in [Howe–Lauter–Top, pp. 131–132](https://www.math.rug.nl/~top/howelauter.pdf).

## 3. The remaining candidate from manYPoints

For g(x)=x−4, take A=E with t=−6 and B with t=−10 repeated four times. The shared subgroup is E[n] and lies in ker(F_E+[5]), whose order is 5·4=20. Its subgroup order n² divides 20. The only possibilities are n=1 and n=2. Thus C maps to E with degree at most 2, but E has 26−(−6)=32 points. It follows that #C≤64, contradicting 72.

This argument uses the full Frobenius, not just F+V. The latter alone merely gives n dividing 4 and does not rule out the degree-four cover.

## 4. Check of the other polynomials

The product of the positive roots of g is an integer ≥1. By AM–GM, m=5 is impossible since the product would be ≤(4/5)⁵. For each m≤4 the elementary symmetric coefficients e_j satisfy 1≤e_j≤⌊binomial(m,j)(4/m)^j⌋ by Maclaurin's inequalities. At m=4 the product forces equality in AM–GM. At m=2 and m=3 one checks the integer pairs or triples of coefficients by the quadratic or cubic discriminant; for the cubic a nonnegative discriminant gives all real roots, counting multiplicity. The coefficients alternate in sign, so no real root is nonpositive. The exact list is:

| g(x) | Exclusion |
|---|---|
| x−4 | Section 3 |
| x²−4x+1 | Resultant 1 against the zero-root component |
| x²−4x+2 | Frobenius kernel obstruction below |
| (x−3)(x−1) | Elliptic factor with t=−9 below |
| (x−2)² | Involution obstruction below |
| (x−1)(x²−3x+1) | Resultant 1 against the zero-root component |
| (x−2)(x−1)² | Split off (x−1)²: resultant 1 against x(x−2) |
| (x−1)⁴ | Resultant 1 against the zero-root component |

**x²−4x+2.** The two-dimensional component A on which g(U)=0 meets the zero-root component in a subgroup Δ killed by 2, since U is zero on Δ. It also lies in ker(F_A+[5]), of order 25·2=50. Its order is a power of 2 dividing 50 and also a square, so Δ is trivial, a contradiction.

**(x−3)(x−1).** Separate the elliptic factor with u=1. Its complement is killed by U(U−[3]), which acts as −2 on this elliptic factor. Thus E[n] is killed by 2 and n≤2. E has t=−9 and 35 points, so #C≤70.

**(x−2)².** Separate A of dimension 2, on which U=[2], from B of dimension 3, on which U=0. Then Δ is killed by 2 and its order divides 25·4=100 by the Frobenius constraint, hence |Δ|≤4. The map (+1,−1) on A×B fixes the kernel of the addition isogeny because Δ is killed by 2. It descends to J, preserves the polarization (the pullback to A×B is the orthogonal product), and is neither +1 nor −1. By strong Torelli, this automorphism or its negative is induced by a curve involution; it is defined over 𝔽₂₅ by Galois equivariance and faithfulness of the curve action on the Jacobian. See also Howe–Lauter, Theorem 2.2(b). Its quotient π:C→D has genus g_D equal to the dimension of the positive eigenspace, 2 or 3, and the image of π^*:J_D→J is the corresponding embedded factor. Indeed π^* has finite kernel by π_*π^*=[2], and the image lies in the invariant part, of the same dimension as J_D.

Riemann–Hurwitz says π is ramified if g_D=2, and étale if g_D=3. The kernel of π^* has order k=1 in the ramified case and k≤2 in the étale case: it is in J_D[2], and over the algebraic closure each nontrivial such class defines an étale quadratic cover that becomes split over C, hence would have to be C→D itself. Since the characteristic is 5, this kernel is étale. The pullback of J's canonical polarization to J_D along π^* equals twice the canonical polarization of J_D by the adjoint relation with the norm. The degree of the polarization restricted to the image is therefore 2^(2g_D)/k², at least 16 in either case. But Section 2 identifies the degree of each factor's restricted polarization with |Δ|≤4. This is impossible.

No candidate at 72 remains. The published 71-point curve therefore attains the maximum.

## Replay and scope

Run `python independent.py` for the discriminant enumeration, or `python check.py` for the SymPy/Sturm enumeration and integer degree checks. Both use exact arithmetic; neither is a formal verification of the geometry. No prior Research1 cover-enumeration output is required for this proof.
