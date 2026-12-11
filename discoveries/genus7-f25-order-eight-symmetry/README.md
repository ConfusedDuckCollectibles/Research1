# An order-eight symmetry obstruction for 85 and 86 points in genus seven over F25

**Result.** A smooth, projective, geometrically connected genus-seven curve over F₂₅ whose **F₂₅-rational** automorphism group has order divisible by eight has at most **84 rational points**. The bound is attained by the normalization of `y^8=x(x−1)(x−2)^3`, which has a cyclic order-eight action. In particular this excludes the two nonabelian order-eight actions without assuming that their quotient is rational. For one of the two candidate 86-point zeta polynomials, even an order-four subgroup is impossible.

This uses the earlier [84–86 bound and classification of the two 86-point types](../genus7-f25-86-four-types/) and, for the cyclic 85-point case and one noncyclic 86-point case, the [exact tame cyclic bound over the projective line](../genus7-f25-tame-cyclic-covers/). Those inputs are computer-assisted. This reduction does not narrow the unrestricted 84–86 interval. It does not concern automorphisms only defined over an extension field.

## A zeta congruence for 2-group actions

Let a group of order `n`, a power of two, act faithfully over F₂₅. Write `Y` for the quotient, `h` for its genus, and `P_X` for the integral zeta numerator of a curve `X`. At a closed base place of degree `d`, let `e,f` be its inertia and residue degrees. All places above it have those degrees and their number is `n/(ef)`. Their joint Euler denominator reduces modulo two to
`(1−t^(df))^(n/(ef)) = (1−t^d)^(n/e)`,
as `f` is a power of two. Multiplying, cancelling the unramified factors, and using `25 ≡ 1 (mod 2)` gives

```text
P_C(t) (1−t)^(2n−2) = P_Y(t)^n · ∏_Q (1−t^deg(Q))^(n−n/e_Q)   mod 2.
12 = n(2h−2) + ∑_Q (n−n/e_Q) deg(Q).
```

The second equality is tame Riemann–Hurwitz and the products/sums range over branched closed places. The local argument is the 2-group version of the prime-degree congruence in [Hasse–Weil Zeta Functions Modulo a Prime](https://arxiv.org/abs/2606.05340).

## Excluding 85 points

If eight divides the rational automorphism group order, a Sylow 2-subgroup contains an order-eight subgroup. For this action `h≤1` by Riemann–Hurwitz. If the subgroup is noncyclic, geometric inertia is cyclic and proper, so a rational base place contributes either zero or the even integer `8/e` rational points. The total is even.

For a cyclic subgroup and `h=0`, use the earlier tame cyclic bound (a genus-zero curve over a finite field is a projective line). If `h=1`, the entire ramification budget is 12, allowing at most one geometric inertia-eight point. Over the algebraic closure the extension is Kummer, `u^8=F`; an odd valuation of `F` is equivalent to inertia eight. A principal divisor has degree zero, hence its number of odd valuations is even. There cannot be any inertia-eight points, making the rational count even in this case too.

## Excluding 86 points

The [two surviving types](../genus7-f25-86-cubic-cover/) have shifted real Weil polynomials `(x−4)(x−1)^6` and `x^4 B(x)`, respectively, with `B(x)=x^3−10x^2+29x−25`. With `x=t^(-1)+25t+10`, their ordinary numerators reduce respectively to

```text
(1+t)^2 (1+t+t²)^6,
(1+t)^8 (1+t³+t⁶).
```

In the second type a primitive ninth root is a simple zero. In the congruence, a zero contributed by `P_Y^n` has multiplicity at least `n` and one contributed by a branch place at least `n/2`. Thus no action of order four (and a fortiori none of order eight) is possible.

In the first type a primitive cube root has multiplicity exactly six. For `n=8`, no contribution from `P_Y^8` is possible. The only way to get six is exactly one place of inertia order four and degree an odd multiple of three: the possible branch contributions with odd degree are 4, 6 or 7, and an even degree doubles at least the smallest. Therefore this place uses at least 18 of the ramification budget. The budget for `h=1` is 12, so `h=0` and the budget is 28. The place has degree three; the remaining 10 units are exactly one rational inertia-four and one rational inertia-two place. There are no other branch places.

Now let `V` be the maximal elementary abelian 2-quotient of the order-eight group. Denote by `p,q,r` the images of inertia generators at the places of respective degree/order `(3,4),(1,4),(1,2)`. Every linear character on `V` must see an even number of geometric branch points, by Riemann–Hurwitz for its double cover of the line. All three degrees are odd, so `p+q+r=0`. The images must span `V` or a nontrivial character would give an unramified geometric double cover of the line.

* In `C8` all three images vanish, so they do not span. In `C2^3` there is no order-four inertia.
* In the dihedral order-eight group the order-four subgroups coincide, so `p=q` and `r=0`; the images cannot span. In the quaternion group the unique order-two subgroup maps to zero, likewise forcing `p=q` and failure to span.
* In `C4×C2` spanning forces independent `p,q`. Take the character sending `p` to 0 and `q` to 1. It also sends `r` to 1. Its intermediate double cover has precisely the two rational branch places and genus zero. The kernel contains the inertia subgroup of order four at the degree-three place, so it is cyclic of order four. Thus the original curve is a tame cyclic degree-four cover of an F₂₅-projective line, which the prior exact cyclic bound excludes.

The degree-eight witness is from the earlier cyclic calculation, not a new lower bound. The 84-point arithmetic can be replayed with `python3 check.py`, along with the mod-two reductions, the branch-budget search and the inertia-character table. The proof above specifies why that finite table is exhaustive. Prepared with AI assistance; not externally peer reviewed.
