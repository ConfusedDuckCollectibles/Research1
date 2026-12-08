# Maximum of 80 points for genus six over 𝔽₂₅

Let N₂₅(6) denote the maximum number of rational points of a smooth projective geometrically integral genus-six curve over k=𝔽₂₅. [manYPoints](https://manypoints.org/Details.aspx?g=6&q=25) gives 80 ≤ N₂₅(6) ≤ 82, with [Kawakita's Edge sextic](https://manypoints.org/upload/kawakita.pdf), Table 2, furnishing 80. The upper bound is from [Howe–Lauter](https://arxiv.org/abs/1202.6308). We exclude every real Weil polynomial for counts 81 and 82.

## 1. Notation and obstructions

On a hypothetical Jacobian J let π be the 25-power Frobenius and ν its 25-power Verschiebung. Each real Weil root t is the sum of paired Frobenius roots α,β, with αβ=25 and −10≤t≤10. Put u=t+10 and U=π+ν+[10]. Then #C=86−Σu. We call s=Σu the defect, and write g(x) for the product of x−u over the strictly positive u's, with multiplicity. If m=deg g, then the product of its roots is an integer ≥1. AM–GM gives m≤s. Each elementary symmetric coefficient e_j is between 1 and floor(binomial(m,j)(s/m)^j), by Maclaurin's inequalities. With these finite bounds, exact real-root enumeration gives the two tables below. Their entries are the expanded polynomials checked by [check.py](check.py), expressed in factored form when useful. Since their coefficients alternate, real roots are necessarily positive.

A partition of distinct real Weil factors gives embedded abelian subvarieties A and B with no common simple isogeny factor. The restriction J→A^∨ obtained from the principal polarization has connected kernel (the dual of J/A) and kills B. Thus B is the polarization complement, and Δ=A∩B is the kernel of the restricted polarization on either component. In particular its finite group-scheme order is a square. Addition A×B→J has kernel {(δ,−δ): δ∈Δ}. If Δ is trivial, J splits as a principally polarized abelian variety, impossible for a curve Jacobian. Polynomials in U annihilate their designated components by semisimplicity of Frobenius. If the annihilating polynomials on the two sides have resultant 1, then Bézout forces Δ to be trivial. See Howe–Lauter, Theorem 2.2 and Lemma 2.3.

When B is the zero-root component, π_B=[−5] by semisimplicity, and Δ is killed by g(0) and lies in the kernel of π_A+[5]. The order of that kernel is 5^m·|g(0)|: each paired factor of the degree is (α+5)(β+5)=5u. In particular for |g(0)|=1, 2 or 3 there is no nontrivial permitted square order. This uses degrees as group-scheme lengths, not just counts of geometric points.

If A is an elliptic curve E, the restricted polarization corresponds to [n] for some positive n under its canonical principal polarization; Δ=E[n]. The polarized adjoint J→E, composed with an Abel–Jacobi map from a rational point of C, gives a map f:C→E over k of degree n: its pushforward is the adjoint and pullback is E→J, so f_*f^*=[n]. Thus #C≤n·#E. See Howe–Lauter, Lemma 4.3.

### Involution obstruction for 2+4 factors

Suppose A has dimension 2, B has dimension 4, and Δ is killed by 2 with |Δ|≤4. Then (+1,−1) on A×B fixes the kernel of addition, descends to J, and preserves the principal polarization: its pullback to A×B is the orthogonal product of the restricted polarizations. Neither sign is the identity on all of J. By strong Torelli (compare Howe–Lauter, Theorem 2.2(b)), this involution or its negative is induced by an involution of C. The induced curve involution descends to k by faithfulness of the curve action on J. Its quotient D has genus 2 or 4, the dimension of the relevant invariant factor. The genus-four case is impossible by Riemann–Hurwitz: 2·6−2 < 2(2·4−2). The genus-two quotient is ramified.

For a ramified double cover f:C→D in odd characteristic, f^*:J_D→J has trivial kernel. Indeed the norm identity puts the kernel in J_D[2]; a nonzero element would give an étale double cover of D trivialized on C, hence equal to C→D, contradicting ramification. The image is the invariant factor A and the pullback of λ_J along f^* is 2λ_D by the pushforward–pullback identity. Its degree is 2⁴=16. This contradicts |Δ|≤4.

## 2. Excluding 82 points (defect four)

| g(x) | Obstruction |
|---|---|
| x−4 | E has trace −6 and 32 points. n² divides 5·4=20, so n≤2 and #C≤64. |
| x²−4x+1 | Unit constant. |
| x²−4x+2 | Square-order obstruction against the zero-root component. |
| (x−3)(x−1) | Split off the elliptic u=1 factor. The polynomial x(x−3) on the rest takes value −2 at 1, so n≤2 and #C≤2·35=70. |
| (x−2)² | Δ killed by 2, since U=[2] on A; |Δ|≤4, since it divides 100 and is 2-primary and square. Apply the 2+4 involution obstruction. |
| (x−1)(x²−3x+1) | Unit constant. |
| (x−2)(x−1)² | Split off u=1, on which x(x−2) takes value −1. |
| (x−1)⁴ | Unit constant. |

## 3. Excluding 81 points (defect five)

| g(x) | Obstruction |
|---|---|
| x−5 | The characteristic-five obstruction in Section 4. |
| x²−5x+1 | Unit constant. |
| x²−5x+2 | Square-order obstruction. |
| x²−5x+3 | Square-order obstruction. |
| (x−1)(x−4) | Δ is killed by 4 and its order divides 100, hence is 1 or 4. If order 4, it is not cyclic: the kernel of its (separable) restricted polarization has a perfect alternating pairing. Thus it is killed by 2. Apply the 2+4 involution obstruction. |
| x²−5x+5 | Not the real Weil polynomial (in shifted coordinates) of an abelian surface: see below. |
| (x−2)(x−3) | Split off elliptic u=2, on which x(x−3) takes value −2; #C≤2·34=68. |
| (x−1)(x²−4x+1) | Unit constant. |
| x³−5x²+6x−1 | Unit constant. |
| (x−1)(x²−4x+2) | Square-order obstruction. |
| (x−2)(x²−3x+1) | Square-order obstruction. |
| (x−1)²(x−3) | Square-order obstruction. |
| (x−1)(x−2)² | Split off u=1, on which x(x−2) takes value −1. |
| (x−1)²(x²−3x+1) | Unit constant. |
| (x−1)³(x−2) | Split off u=1, on which x(x−2) takes value −1. |
| (x−1)⁵ | Unit constant. |

For x²−5x+5, undoing the shift gives t²+15t+55. The characteristic polynomial of π on the putative surface is T⁴+15T³+105T²+375T+625. Its 5-adic Newton polygon has coefficient valuations 4, 3, 1, 1, 0 from low degree to high. The slopes of the isocrystal are 3/4 and 1/4, each of multiplicity two (normalize by v₅(25)=2). A slope with reduced denominator 4 must have multiplicity divisible by 4 by Dieudonné–Manin. This excludes the factor.

## 4. Characteristic-five gluing cannot occur

For g(x)=x−5, A=E is elliptic of trace −5 and B has π_B=[−5]. The square n²=|E[n]| divides 25, and n=1 would split the Jacobian. Therefore Δ=E[5] would have to embed over k into B[5].

Use the contravariant Dieudonné modules over W(k). Let F and V denote the 5-power semilinear operators, with FV=VF=5. Their squares are linear because k=𝔽₂₅; F² represents 25-power Frobenius on the Dieudonné isocrystal. The finite group scheme of 5-torsion corresponds to reduction of the module modulo 5. These conventions and the characteristic-polynomial comparison are described, for example, in [the Dieudonné notes of Dembélé, §10](https://swc-math.github.io/aws/2024/PAWSDembele/2023PAWSDembeleNotes.pdf) and [the discussion of crystalline slopes in Formal groups arising from algebraic varieties](https://www.numdam.org/item/10.24033/asens.1322.pdf).

On the module of B, F²=−5, so F(F+V)=F²+5=0 and the injectivity of F gives F+V=0, also modulo 5. Any subgroup over k of B[5] therefore has F+V=0 on its Dieudonné module, since the functor turns an inclusion into a surjection. Here it is essential to use modules over 𝔽₂₅ so that F and V are semilinear for the same field automorphism.

On the rank-two module of E, the characteristic polynomial of F² is T²+5T+25. Consequently det(F²+5)=25 has 5-adic valuation 2, while the determinant of the matrix for semilinear F has valuation 1: the determinant valuation for F² is twice that of F. Since F(F+V)=F²+5, the determinant valuation of the matrix for F+V is 1. If F+V vanished modulo 5, every entry of its rank-two matrix would be divisible by 5, giving determinant valuation at least 2. Therefore F+V does not vanish on the module of E[5]. The required inclusion in B[5] does not exist.

All candidates at 81 and 82 have been excluded. With the published lower bound, **N₂₅(6)=80**.

## Reproduction and scope

The script reproduces the 8 and 16 positive-root polynomials at defects four and five, respectively, with two exact algorithms, and checks the elementary determinant and kernel arithmetic. The arguments with polarizations, involutions and finite group schemes are deductive, not software-certified. The proof does not require unpublished code or an exhaustive enumeration of curves.
