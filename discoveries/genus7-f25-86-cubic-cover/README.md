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
