# The cubic map of a candidate 86-point genus-seven curve cannot be cyclic

For a genus-seven curve over F₂₅ with shifted real Weil polynomial \((x-4)(x-1)^6\), the trace −6 elliptic quotient would give a degree-three map. **That map cannot be cyclic.** If it has full symmetric monodromy, its discriminant double cover has genus seven with no totally ramified places on the cubic map, or genus six with exactly one, which must be rational. The obstruction does not exclude the remaining non-Galois possibilities, and the [overall range](../genus7-f25-86-four-types/) remains **84–86**.

## Why there is a cubic map

Here \(x\) is the shift of the real Frobenius trace by +10. The factor \(x-4\) corresponds to an elliptic curve \(E\) of trace −6, while \(x-1\) corresponds to an elliptic curve of trace −9. The reduced resultant of the distinct real factors is 3. As in the [previous exclusions](../genus7-f25-86-four-types/), the elliptic restriction polarization induces a map \(C\to E\) whose degree divides 3. Degree one does not fit the genera (or point counts), so the map has degree three. In characteristic five it is separable, and its Galois closure is tame. At least 22 of the 32 rational base places have three rational points above them: the other fibers contribute at most two each, and \(86-2\cdot32=22\). In particular the Galois closure has a rational place and full constant field F₂₅.

Write \(N_n(C)=\#C(\mathbb F_{25^n})\). The Weil factors give \(N_1(C)=86\) and \(N_2(C)=454\). For example, the second-power Frobenius traces of the two elliptic types are \((-6)^2-50=-14\) and \((-9)^2-50=31\). Thus \(N_2(C)=626-(-14+6\cdot31)=454\).

## Cyclic case

Riemann–Hurwitz makes the sum of degrees of the branch places equal to six, since each is totally ramified and contributes twice its degree. Let \(r\) be the number of rational branch places and \(i\) the number of rational inert places. All remaining rational fibers split, so

    2r + 3i = 3·32 − 86 = 10.

The only solutions are \((r,i)=(2,2),(5,0)\). Five rational branch places would leave branch degree one, which would itself have to be rational; that option is impossible. With two rational branch places, the other four degrees come from either one degree-four place or two degree-two places.

But a rational inert place remains inert over F₆₂₅. The extra points over F₆₂₅ must therefore come over degree-two base places: a split place contributes six, a ramified place two, and an inert place none. Since \(N_2(C)-N_1(C)=368\equiv2\pmod6\), the number of degree-two ramified places is 1 modulo 3. Neither zero nor two works.

## Non-Galois case

Let \(X\) be the \(S_3\) Galois closure, and \(D=X/A_3\) its quadratic sign cover of \(E\). Write \(P_D(t)\) for the numerator of the zeta function \(Z_D(t)=P_D(t)/((1-t)(1-25t))\). The quotient \(Z_C/Z_E\) has the Euler factors of the standard two-dimensional representation: for instance, this follows from decomposing the permutation representation on three letters into the trivial line and the standard plane. This is also the usual [Artin formalism for cubic extensions](https://math.bu.edu/people/rohrlich/pcmi.pdf).

At every unramified place, the standard Euler denominator agrees modulo 3 with the denominator for \(Z_D\). At a split place both denominators are \((1-u)^2\), with a transposition both are \(1-u^2\), and with a 3-cycle the standard denominator \(1+u+u^2\) reduces to \((1-u)^2\). Here \(u=t^{\deg Q}\) for a base place \(Q\). At simple ramification the inertia-invariant standard subspace has dimension one and Frobenius is trivial on it: the normalizer of a transposition subgroup is itself. Both denominators are \(1-u\). At total ramification the standard subspace of inertia invariants is zero. The sign cover splits there: since \(25^{\deg Q}\equiv 1\pmod3\), tame Frobenius centralizes the order-three inertia group, and its centralizer in \(S_3\) is \(A_3\). Therefore the sign-cover denominator there is \((1-u)^2\), but the standard denominator is 1.

Multiplying these local identities gives the polynomial congruence

    P_D(t) · ∏_{Q totally ramified} (1−t^deg Q)^2
        ≡ (1−t)^2 (1+t²)^6   (mod 3).

The right side uses \(Z_C/Z_E=(1+9t+25t^2)^6\). The multiplicity of \(t=1\) is two, so the product has at most one factor \((1-t^d)^2\) and \(3\nmid d\). Riemann–Hurwitz gives \(d\le 6\). Among \(d=1,2,4,5\), only \(d=1\) divides the right side in this form: even \(d\) contributes \(t+1\), and \(d=5\) contributes fifth roots other than one. Consequently the possibilities are:

| Totally ramified places on the cubic map | Genus of D | Zeta numerator of D mod 3 | Shifted real Weil polynomial of D mod 3 |
|---|---:|---|---|
| None | 7 | \((1-t)^2(1+t^2)^6\) | \(x(x-1)^6\) |
| One rational place | 6 | \((1+t^2)^6\) | \((x-1)^6\) |

The degree of the simple branch divisor is respectively 12 or 10, since a simple branch contributes one degree and a total branch contributes two. The sign cover is branched precisely at simple inertia, giving the stated genera. The shifted congruences follow by substituting \(P_D(t)=t^{g(D)} h_D(t^{-1}+25t+10)\); the substitution is injective on the corresponding polynomials even after reduction.

## How this narrows a search

- With **no total ramification**, \(X\to D\) is an unramified cyclic cubic. The multiplicity of \(t=1\) in \(P_D\bmod3\) bounds the dimension of rational 3-torsion on \(\operatorname{Jac}(D)\) by two. Thus there are at most four \(S_3\) extensions for a fixed sign cover \(D\to E\). Indeed unramified Kummer classes over F₂₅ map to rational 3-torsion with constant classes as kernel. The sign involution acts by −1 on rational 3-torsion (its invariant part maps to \(E\), whose group has order 32), and acts by +1 on constants. Every anti-invariant class has at most one constant twist that is still anti-invariant. Nonzero classes up to inversion give at most \((3^2-1)/2=4\) extensions.
- With **one total place**, \(P_D(1)\not\equiv0\pmod3\). Once the rational split place of \(E\) is chosen, \(X\to D\) has to be ramified over its two preimages with opposite Kummer exponents. Two classes with the same exponents differ by an unramified class, which here must be constant. Again at most one twist is anti-invariant; exchanging the exponents takes the inverse class and does not change the extension. This gives at most one \(S_3\) extension for each such place and fixed \(D\to E\).

These are bounds on candidates, not assertions that the remaining covers occur. Run the accompanying Python/SymPy script to reproduce the point-count, branch-type and polynomial arithmetic.

## Addendum: the other surviving 86-point Weil type also forces a non-Galois cubic

For the remaining type \(x^4 B(x)\), \(B(x)=x^3-10x^2+29x-25\), the maximal fourfold's elliptic factor has trace −10 and 36 rational points. The following refinement proves that a curve of this type, if it exists, has a degree-three map to that elliptic curve. The cubic again cannot be cyclic. Its sign double cover has genus **4–7**; the total branch divisor on the cubic has degree at most three and is supported in degrees one or three.

### Forcing degree three

The restriction kernel \(H\) on the maximal fourfold has order 25 and is killed by 5, by the determinant bound and the exclusion of trivial gluing. On its Dieudonné module \(F+V=0\), as in the [rank-three ramified calculation](../genus7-f25-86-four-types/). On the complementary threefold, the endomorphism \(x=(F+V)^2\) has minimal polynomial \(B\). Modulo 5, this polynomial is \(x(x-1)(x+1)\), so the Dieudonné module at 5 splits integrally into the three factors by Hensel lifting and the corresponding idempotents. The unique zero-residue root has valuation two (its constant term has valuation two and the root is simple modulo 5). Its summand has height two and dimension one: the quadratic for \(F_{25}\) has trace the lifted root minus 10, of valuation one, and constant term 25, so it is supersingular. The common kernel is supported there since \(x\) is invertible on the other two summands. Since \(H\) is killed by 5 and has order 25, it is this full height-two summand's 5-torsion, of type \(I_{1,1}\), not \(\alpha_5^2\).

As before, quotient the maximal factor by an isotropic order-five subgroup to reach a principally polarized maximal fourfold. Its quaternionic Hom lattice is one of eight known principal classes; the original lattice embeds as the preimage of a hyperplane in the residue space \(\mathbb F_{25}^4\). The hyperplane's finite Hermitian form must be nondegenerate. To see this, at the quaternion uniformizer \(\Pi\) write the isogeny as a rank-three map modulo \(\Pi\); the reduction of the pulled-back Hermitian matrix is then the Gram form on the hyperplane with one extra zero dimension. A degenerate hyperplane gives rank two and hence nonzero elementary divisor exponents \(1,1\), because the reduced norm of the isogeny's pulled-back polarization is 25 and the reduced norm of \(\Pi\) is 5. The kernel would then be \(\ker\Pi\oplus\ker\Pi\simeq\alpha_5^2\) geometrically, contrary to the required type. A nondegenerate hyperplane has rank three and exponent 2 on the last elementary divisor.

The exact search in `ramified-min.cpp` considers all 16,276 projective hyperplanes per principal class. It discards the 3,276 degenerate ones per class, checks degree 1 and 2 maps (insufficient for 86 points), and checks the birational two-map genus obstruction of the preceding package with map degrees at most 6. There are 288 branches left, 72 in principal class 6 and 216 in class 7. **Each** has minimum elliptic map degree exactly three. The program checks the finite Gram rank on survivors by elimination in a kernel basis. This is not a count of 288 distinct polarized varieties or curves.

### What the cubic can look like

Use \(\overline{\phantom P}\) to denote reduction modulo 3. If the cubic to the trace −10 curve were cyclic, the local Euler denominators of the cubic and the base cubed coincide modulo 3 at all unramified places, including inert ones because \(1-u^3=(1-u)^3\). At each total branch the denominator changes from \((1-u)^3\) to \(1-u\). Thus \(\overline P_C(t)(1-t)^4 = \overline P_E(t)^3\prod_Q(1-t^{\deg Q})^2\). The right side is a square because \(P_E(t)=(1+5t)^2\). The left is not: writing \(R(t)=t^3 B(t^{-1}+25t+10)\), its reduction contains the irreducible sextic \(\overline R(t)\) with multiplicity one. The exact factorization is replayed by `check-ramified.py`.

For the \(S_3\) case use the same sign-cover local congruence as above, with right side \((1-t)^8\overline R(t)\). Every totally ramified base place has degree at most six by Hurwitz. Since \((1-t^{\deg Q})^2\) must divide this polynomial, possible degrees are 1 or 3: even degrees give a \(t+1\) factor, and degree five gives a quartic factor absent from this polynomial. In either allowed degree the multiplicity of \(t=1\) in that square is twice the degree. Thus their total degree is at most four. If it were four, the sign cover would have genus three and \(\overline P_D=\overline R\).

That last case is impossible. For each rational base place, the cubic's deficit from three rational points is at least the sign cover's deficit from two. Thus \(N_1(D)\ge 86-36=50\). A genus-three sign cover with that many points over F₂₅ has nonnegative shifted roots with sum at most six, and its shifted polynomial is congruent to \(B(x)\bmod3\). If that root sum is \(d\), the congruence forces \(d\equiv1\), the quadratic elementary symmetric coefficient to be 2, and the product to be 1, all modulo 3. The elementary inequalities for three nonnegative roots bound the latter two numbers by \(d^2/3\) and \(d^3/27\). Only \(x^3-4x^2+2x-1\) and \(x^3-4x^2+5x-1\) survive; their discriminants −107 and −23 are negative, so neither has three real roots.

Run `sh replay-ramified.sh` for the lattice census and arithmetic of this addendum. It reuses the verified quaternionic principal data in the earlier packages. Neither remaining Weil type is fully excluded.
