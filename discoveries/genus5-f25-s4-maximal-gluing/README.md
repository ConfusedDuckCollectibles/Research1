# Maximal elliptic gluing excludes a genus-five S₄ branch signature

A putative 72-point genus-five curve over F25 cannot have geometric S₄ inertia signature `(0,1,3,0)` in the [degree-four reduction](../genus5-f25-s4-ramification/). The overall [71–72 point problem](https://manypoints.org/Details.aspx?g=5&q=25) remains open. The obstruction below rules out a genus-four Jacobian under an extra rationality hypothesis; it is not an assertion about arbitrary genus-four curves with that Weil polynomial.

## From the branch profile to the cubic resolvent

Use the [Prym torsion condition](../genus5-f25-s4-prym-torsion/). The cubic resolvent R=Z/D₈ has genus four in this signature and its full geometric 2-torsion is rational. The 3-cycle places split in the sign quotient over their residue fields: cube roots of unity are rational, so residue Frobenius must preserve the two opposite cubic inertia characters. We use this restriction at closed places of degree one and two.

The Python and C++ replays tabulate Frobenius classes in the five quotients over F25 and F625. The stated branch data and the first two coefficients of the torsion condition leave two profiles, with total rational/geometric-degree-at-most-two base branch counts `(1,1)` and `(4,4)`. Both have the same two power traces `p₁=−14, p₂=−10` on the three reciprocal eigenvalue pairs of the two-dimensional representation's multiplicity space. The remaining elliptic factor, from the base, has trace −6.

Write the three real Weil roots in that multiplicity space as xᵢ. Then Σxᵢ=−14 and Σxᵢ²=p₂+6·25=140. Put uᵢ=(xᵢ−2)/4. By the Prym torsion condition these have a monic integral polynomial, all roots lie in [−3,2], and their first two root sums are −5 and 13. The polynomial must therefore be `u(u+2)(u+3)+c` with integer c. At −3 its value is nonpositive, hence c≤0. Its left local maximum occurs in [−3,−2], where `u(u+2)(u+3)≤3/4` (set t=u+3 and use t(1−t)≤1/4). Three real roots, counted with multiplicity, require this maximum plus c to be nonnegative. Thus c=0. The real Weil polynomial of J(R) is

```
(T+10)(T+6)^2(T−2).
```

## Why that polynomial and full rational 2-torsion cannot coexist

Let F be Frobenius and V its Verschiebung on J(R). Since F−1 kills J(R)[2], it is divisible by [2] as an endomorphism. The identity
`F(F+V−2)=(F−1)^2+24` then shows F+V−2 kills J(R)[4], because F is invertible on the prime-to-5 group J(R)[4]. Consequently `Θ=(F+V−2)/4` is an actual endomorphism over F25, not just an operator on a Tate module.

Let A be the elliptic subvariety of trace −10 and B the complementary abelian subvariety with real Weil factors (T+6)²(T−2). These are orthogonal for the principal polarization: F+V is Rosati self-adjoint and its relatively prime factors separate them. On A, Θ(Θ+2) acts as [3]; on B it acts as zero. Indeed Frobenius is semisimple and the Θ-eigenvalues on B are −2 and 0. It follows that the polarization kernel on A, A∩B, lies in A[3]. The degree of the restricted polarization is a square (on an elliptic curve it is [n] under the canonical principal polarization). If the kernel is nontrivial it must equal A[3].

On A, Frobenius is the scalar [−5], so all nine points of A[3] are rational. But B has exactly `32²·24` rational points, divisible by 3 and not 9. Therefore A[3] cannot embed into B. The kernel must be trivial, splitting J(R) as a principally polarized product, which a smooth geometrically connected curve's Jacobian cannot be. This is the usual polarization-gluing argument, applied to the **integral shifted** Frobenius-plus-Verschiebung operator rather than the unscaled one. See [Howe–Lauter](https://arxiv.org/abs/1202.6308) for the gluing framework.

## Replay

Use this directory alongside the repository's earlier `genus5-f25-s4-prym-torsion` directory:

```sh
python3 check.py
g++ -O2 -std=c++17 independent.cpp -o /tmp/resolve0130
/tmp/resolve0130
```

The C++ implementation uses the previously tabulated inertia orbits and directly solves for local class counts; Python computes coset orbit data and uses a different loop ordering. The gluing obstruction applies to both retained profiles without assuming they are realized as curves or enumerating all their potential covers. This computer-assisted exclusion has not been externally peer reviewed.
