# Abelian surface projections and the last defect-six case

## 1. A restriction with square degree

Let C be a smooth projective geometrically integral curve of genus G with Jacobian J and its canonical principal polarization λ_J. Let i:A→J embed an abelian surface and write λ_A=i^∨λ_J i. All of this section can be checked over an algebraic closure; in particular no rational base point is required. If deg λ_A is 4 or 9, then G is at most 3 or 4, respectively.

To see this, project an Abel–Jacobi copy of C into X=A^∨ by p=i^∨λ_J. The map p is surjective, so the reduced image D of C generates X (its translates are not contained in a proper abelian subvariety). Let u denote the map from the normalization D̃ to X, let h:C→D̃ have degree d, and set ψ=u_*u^*:X^∨→X using the Jacobian of D̃. Here u_* sends a degree-zero divisor class to the sum of its images in X, and u^* is pullback on Picard varieties. The homomorphism induced by C→X is p; its transpose, via the canonical principal polarization, is i, up to the Abel–Jacobi sign convention. By pushforward and pullback of divisors along h, the corresponding composite from X^∨ to X is dψ, also ±λ_A. Indeed h_*h^*=[d], including inseparable degree.

Put b=D²/2=p_a(D)−1 by adjunction on the abelian surface. The curve D is ample: otherwise its translation stabilizer would have positive dimension and the irreducible curve would be a translate of an elliptic curve, contradicting generation. See [Caro–Pasten, Lemma 5.1 and §5.1](https://arxiv.org/abs/2102.01055). Thus b is a positive integer. We claim deg ψ=b², including in positive characteristic.

Write φ_D(x)=[(D+x)−D]. For generic x let S(x) be the group sum of the intersection cycle D·(D+x). The pullback of this divisor to D̃, pushed to X, gives the same zero-cycle in X by the projection formula. The Matsusaka–Morikawa identity [Caro–Pasten, (5.2)] identifies the differences S(x)−S(y) with ψφ_D(x−y). Translating the cycle for −x by x gives the cycle for x, with each of its D² points counted with intersection multiplicity. Hence S(x)−S(−x)=[D²]x, giving 2ψφ_D=[D²]. The equality on a dense open set is an equality of homomorphisms. Since there is no torsion in Hom of abelian varieties (a homomorphism into a finite group scheme from a smooth connected abelian variety is zero), this gives ψφ_D=[b], also in characteristic two. With the opposite translation convention the signs reverse, which does not affect degrees. Now deg φ_D=b² by Riemann–Roch for the polarization, so degree multiplicativity gives deg ψ=b⁴/b²=b².

Combining the equations,
```
sqrt(deg λ_A) = d² b.
```
For sqrt(deg λ_A)=2 or 3, d=1. Thus C is the normalization of D and G≤p_a(D)=b+1. This is an intersection argument on the dual surface, not an assertion that the projection is separable in advance.

## 2. Application to defect six on a square field

Set q=r² and write the defect as s=1+q+2rG−#C(F_q). The [half-field gluing theorem and exact coefficient screen](../half-frobenius-gluing/proof.md) imply that if G≥7 and s=6, the only possible real Weil polynomial is `(t+2r)^(G−2)(t+2r−3)^2`. In that class the non-maximal factor A is an abelian surface. Its induced polarization has degree dividing the evaluation of its real Weil polynomial at −2r, namely 9. The degree is a square and cannot be 1, because that would split the principally polarized Jacobian. So it equals 9, contradicting §1. Therefore defect six is impossible in genus at least seven over every square finite field.

## 3. Defect seven for the two genus-seven examples

For G=s=7, shift real Weil roots by 2r to make them nonnegative. If all seven shifted roots are positive, their product is a positive integer at most 1 by AM–GM, and equality forces all seven to be 1.

Otherwise the earlier exact screen for defect seven lists 16 possible polynomials for the positive shifted roots after the gluing order test. Constants of absolute value 4, 8 or 12 give joining order 4 and are excluded by the predecessor's involution argument (both factors have dimension at least two in the list). The two remaining candidates are `x²−7x+9` and `(x−1)(x−3)^2`.
- In the first candidate A is an abelian surface, again with induced degree 9, impossible by §1.
- In the second, the elliptic factor E corresponding to shifted root 1 has gluing with its complement contained in E[2]. In fact the radical of the shifted complement polynomial is x(x−3), annihilating shifted Frobenius plus Verschiebung on the complement; on E it evaluates to −2. The restricted degree is a square dividing 4, so the dual of the inclusion induces a map C→E of degree at most 2. This is the standard [elliptic projection calculation, Howe–Lauter Lemma 4.3](https://arxiv.org/html/1202.6308v2#S4). The elliptic curve has 24 or 35 points for r=4 or 5, so neither 66 nor 89 points respectively is possible in this candidate.

For r=4 the all-ones candidate would have real Weil polynomial (t+7)^7. Its Jacobian is in the ordinary elliptic-power isogeny class, with full-field Frobenius π satisfying π²+7π+16=0. The integral element a=π+4 satisfies a²=π and a²−a+4=0. By [Howe–Lauter §5, Theorem 5.2](https://arxiv.org/html/1202.6308v2#S5), this ordinary class, including its polarizations, descends to F₄ with Frobenius a. Strong Torelli lifts the descent isomorphism to an isomorphism of curves up to sign. The square of the sign is 1, so the corresponding curve isomorphism satisfies the quadratic descent equation (the action of curve automorphisms on a genus-seven Jacobian is faithful). The descended curve must therefore have Frobenius a or −a acting on its Jacobian. The first sign gives 5−7=−2 points over F₄. In the second sign the trace of the third power for each elliptic pair is (−1)³−3·4·(−1)=11, giving 65−7·11=−12 points over F₆₄. Both signs are impossible.

For r=5 this argument does not rule out the all-ones candidate, whose real Weil polynomial is (t+9)^7. Combining the new cases with the previous exclusions and known lower bounds gives
```
63 ≤ N₁₆(7) ≤ 65
84 ≤ N₂₅(7) ≤ 89.
```
These are upper-bound improvements, not exact point maxima. The finite screen is reproducible independently of the geometric proof through exact Sturm root counts and Hermite trace-matrix tests. None of the geometric deductions is represented as formally verified or peer reviewed here.
