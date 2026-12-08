# Half-field Frobenius and a gluing degree bound

Let r be a prime power and let k=𝔽_{r²}. Let J/k be principally polarized. Suppose its isogeny factors split into a nonzero maximal Frobenius part B, all of whose full-field Frobenius eigenvalues are −r, and a nonzero complement A with no such eigenvalue. Use the embedded abelian subvarieties corresponding to these factors, and let h_A(t) be the real Weil polynomial of A (its real roots t are the sums of paired Frobenius roots).

**Theorem 1.** The order of A∩B as a finite group scheme divides |h_A(−2r)|. In particular, if |h_A(−2r)| is squarefree then J splits as a principally polarized product and cannot be a smooth curve's Jacobian.

**Proof.** For any abelian variety X/k let X' be the twist under the r-power automorphism of k. The double twist identifies canonically with X. Write F_X:X→X' for the relative r-power Frobenius, and V_{X'}:X→X' for the relative r-power Verschiebung of X'. Both maps are natural for morphisms of abelian varieties. We have
```text
F_{X'} (F_X + V_{X'}) = π_X + [r],
```
where π_X is full-field Frobenius: the first composition is π_X, and F_{X'} V_{X'}=[r]. These standard identities can be found in [Snowden's note on Frobenius and Verschiebung](https://websites.umich.edu/~asnowden/teaching/2013/679/L06.html), by iteration of the relative Frobenius and Verschiebung identities.

Frobenius is semisimple, so π_B=[−r]. Consequently F_B+V_{B'}=0. Indeed its image lies in the finite kernel of F_{B'}, and a homomorphism from an abelian variety to a finite group scheme is trivial (it factors through the identity by properness, geometric connectedness and reducedness). Natural inclusions therefore give A∩B ⊂ ker(F_A+V_{A'}), as subgroup schemes, not merely on geometric points.

The isogeny π_A+[r] has degree ∏(α+r)(β+r) over paired eigenvalues with αβ=r². This equals r^(dim A)·|h_A(−2r)|, since (α+r)(β+r)=r(2r+t). The relative Frobenius F_{A'} has degree r^(dim A). Thus F_A+V_{A'} is an isogeny of degree |h_A(−2r)|. Its kernel order gives the divisibility, including on the possibly nonreduced characteristic-primary part.

Finally, A and B are polarization complements: the connected kernel of J→A^∨ is B, since A and B have no common simple isogeny factor. The principal polarization restriction to A and to B has kernel Δ=A∩B. Its degree |Δ| is a square. If |Δ|=1 the addition isogeny is an isomorphism with orthogonal polarizations, so the principal polarization splits. A Jacobian of a smooth geometrically integral curve is indecomposable as a principally polarized abelian variety. Compare [Howe–Lauter, §2](https://arxiv.org/html/1202.6308v2#S2) for the complementary-factor and reduced-resultant approach. Their reduced resultant bounds the exponent of a joining subgroup; Theorem 1 in this special situation bounds its entire order. ∎

The same proof with F_X−V_{X'} gives the endpoint variant |h_A(2r)| when π_B=[+r]. The determinant argument uses the half-field twist, not an assertion that an r-power Frobenius acts as an endomorphism of X over k.

## Consequences for curves over square fields

Write G for the genus and s=1+r²+2rG−#C(k) for the defect from the Weil bound. Shift real Weil roots to u=t+2r, so u≥0 and their sum is s. Let g(x) be the product of x−u over the positive roots only. Their product is a positive integer, so by AM–GM their number m is at most s, and the coefficient bounds from Maclaurin's inequalities are
```text
1 ≤ elementary symmetric coefficient e_j ≤ floor(binomial(m,j)(s/m)^j).
```
When G>s, the zero-root component is nonzero. By Theorem 1, a necessary condition on g is that |g(0)| have a nontrivial square divisor.

We use one general exclusion for the cases in the lists with |g(0)|=4, 8 or 12. Here a nontrivial Δ has order 4 and is killed by 2:

- In odd characteristic Δ is étale and has a perfect alternating pairing, as a polarization kernel. A cyclic group of order 4 cannot carry such a pairing.
- In characteristic two Δ lies in the 2-primary torsion of the supersingular factor B, so over the algebraic closure it is local-local: both Frobenius and Verschiebung are nilpotent on its finite Dieudonné module. If a Witt module of length two were not killed by 2, it would be cyclic over W/4. Both semilinear operators would then have scalar zero modulo 2 by nilpotence, so their composition would be zero, contradicting FV=2 on a cyclic W/4 module. Thus Δ is killed by 2 here too. See the [basic finite Dieudonné identities](https://websites.umich.edu/~asnowden/teaching/2013/679/L06.html).

The orthogonal sign change (+1,−1) on A×B fixes the addition kernel, descends to J and preserves its polarization. It is neither +1 nor −1 on J, also in characteristic two, where negation is still a nontrivial automorphism of an abelian variety. Strong Torelli (compare Howe–Lauter, Theorem 2.2(b)) gives a curve involution inducing this map or its negative. The quotient f:C→D is separable of degree two, even in characteristic two, and has genus h=dim A or dim B. Indeed, the image of pullback from J_D is the connected invariant subvariety, as f_*f^*=[2] and f^*f_* is the sum of identity and the involution.

For completeness, over an algebraic closure, ker f^* has order at most 2, and is trivial for a ramified double cover, in every characteristic. The norm f_*:J_C→J_D is smooth: its differential is surjective because the dual on regular differentials is the injective pullback for a separable map. Quotient J_C by the connected kernel of f_* to obtain an étale isogeny j to J_D. Its degree is |ker f^*| by duality. Pull j back along the Abel–Jacobi embedding of D. This pullback is connected: if a connected component has stabilizer H properly contained in ker j, quotienting the source of j by H yields a nontrivial isogeny to J_D to which the Abel–Jacobi map lifts. After translating that lift to send a base point to zero, the universal property of the Jacobian yields a section of a nontrivial isogeny of abelian varieties of the same dimension, which is impossible. The Abel–Jacobi map of C, composed with the quotient of J_C, lifts f into this connected étale cover of D. Thus its degree divides 2, and it has degree 1 if f is ramified.

The pullback of the principal polarization along f^* is twice the canonical polarization of J_D since pullback and norm are adjoint. The degree of the restriction to its image is therefore 2^(2h)/|ker f^*|². If h≥2 and f is ramified, this is at least 16. If f is étale, h=2 would force G=3 by Riemann–Hurwitz, so in our range h≥3 and the degree is again at least 16. This contradicts |Δ|=4 whenever both factor dimensions are at least 2 and G≥5.

### Defect five

**Theorem 2.** No smooth projective geometrically integral curve of genus G≥6 over a square field has defect exactly five.

There are 16 positive-root polynomials at s=5. The two with a nontrivial square divisor of |g(0)| are (x−1)(x−4) and (x−1)(x−2)², of degrees 2 and 3 and constants of absolute value 4. Since G≥6 both factor dimensions are at least 2 in each case. The involution exclusion applies. ∎

### Defect six

**Theorem 3.** If such a curve has genus G≥7 and defect six, its real Weil polynomial must be
```text
(t+2r)^(G−2) (t+2r−3)^2.
```

The 36 positive-root polynomials at s=6 give seven with a nontrivial square divisor of |g(0)|:
```text
x²−6x+4; (x−2)(x−4); (x−3)²;
(x−1)²(x−4); (x−2)(x²−4x+2);
(x−2)³; (x−1)²(x−2)².
```
Except for (x−3)², the candidates have constant of absolute value 4 or 8 and both factor dimensions at least 2, so are excluded as above. This is a necessary condition, not an existence claim. ∎

### Application to genus seven over 𝔽₂₅

The [prior upper bound is 92](https://manypoints.org/Details.aspx?g=7&q=25), with a known lower bound of 84. Defect four (92 points) has only the following possibilities after the square-order filter: x−4 and (x−2)². The latter is excluded by the involution argument. The former would give an elliptic factor with 32 points and joining order n² dividing 4, hence an induced degree-at-most-two map and at most 64 points. Thus 92 is impossible, and 91 is impossible by Theorem 2. The 90-point case can only have the real Weil polynomial (t+10)⁵(t+7)² by Theorem 3. This proves 84 ≤ N₂₅(7) ≤ 90.

At 89 points the only possibilities are (t+9)⁷ and (t+10)⁵(t²+13t+39). In fact m=7 forces all shifted roots equal to 1 by equality in AM–GM. For m<7 the square-order test, followed by the involution exclusion for |g(0)|=4,8,12, leaves only x²−7x+9 and (x−1)(x−3)². In the latter case the elliptic u=1 factor's gluing is killed by 2, by evaluating x(x−3) at 1. It would give a degree-at-most-two map to an elliptic curve with 35 points, contradicting 89. The remaining quadratic unshifts via x=t+10 to t²+13t+39. These two 89-point candidates are not ruled out here.

Over 𝔽₁₆ the stated [genus-seven upper bound is 69](https://manypoints.org/Details.aspx?g=7&q=16), also defect four. The two possible polynomials after the square-order filter are the same as above. The involution rules out (x−2)², while x−4 forces a map of degree at most two to an elliptic curve with 21 points. Defect five is excluded by Theorem 2, so 63 ≤ N₁₆(7) ≤ 67. Any curve attaining 67 would have real Weil polynomial (t+8)⁵(t+5)² by Theorem 3.

## Verification and relation to earlier results

The exact enumeration of the shifted positive-root polynomials in [check.py](check.py) uses two distinct tests: squarefree Sturm root counts and positivity of the Hermite trace form from Newton sums. Its short output is saved in [replay.txt](replay.txt). These checks do not replace a mathematical review of the proof.

Over 𝔽₂₅ the half-field argument gives a common proof of the decisive joining constraints in the earlier Research1 [genus-five](../../breakthroughs/genus5-f25-maximum/) and [genus-six](../../breakthroughs/genus6-f25-maximum/) notes. The new general claims here are the field-uniform degree and defect obstructions, not a second discovery of those exact counts.
