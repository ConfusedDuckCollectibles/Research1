# Exactly 84 points for tame cyclic covers of the line in genus seven over F25

**Result.** A smooth, projective, geometrically connected genus-seven curve over F₂₅ with an F₂₅-defined tame cyclic Galois map to the projective line has at most **84 rational points**. The normalized curve `y^8 = x(x−1)(x−2)^3` attains 84. This rules out an entire construction for improving the record. It does not settle the unrestricted maximum or exclude noncyclic Galois maps.

“Tame cyclic” here means that the covering degree is coprime to 5. The group acts over the base field. In particular, a degree need not divide 24; the degree-16 case below cannot be handled by assuming the base field contains all its roots of unity.

## How the possible degrees are reduced

Write `n` for the degree and `r_e` for the number of **geometric** branch points of inertia order `e`. Tame Riemann–Hurwitz gives

```text
sum_e r_e (n − n/e) = 2n + 12.
```

There are at least three geometric branch points. With at least five, `sum (1−1/e) ≥ 2.5`, so `n ≤ 24`; with four, one inertia exceeds 2 and `n ≤ 72`. With three, the smallest positive excess of `sum (1−1/e)` over 2 is `1/42` (inertia orders 2, 3, 7). Checking the smallest of the three denominators gives this bound directly, and hence `n ≤ 504`. The inertia orders have least common multiple `n` because a quotient by the subgroup they generate would otherwise give a nontrivial étale cover of the geometric line.

At a closed place of degree `d`, tame Frobenius acts on inertia by the power `25^d`. The Galois group is abelian, so the inertia order `e` divides `25^d−1`; in particular `r_e` is a multiple of the multiplicative order of 25 modulo `e`. For a quotient of degree `D | n` over the line, its local inertia is `e/gcd(e,n/D)`. This determines its genus by the same formula. A curve with at least 85 points needs a quotient of genus `g_D` to have at least `85/(n/D)` points, whereas Weil gives at most `26+10g_D`. When `n/D=3` and the quotient has genus one, use the [earlier exact bound for cyclic cubic elliptic covers](../genus7-f25-cyclic-elliptic-cover-maximum/).

Two independent enumerations of these necessary conditions, one by inertia multiplicities and one by sorted lists of geometric branch orders, leave only:

| Degree | Geometric inertia multiset |
|---:|---|
| 4 | one of order 2, six of order 4 |
| 8 | four of order 8 |
| 16 | one of order 8, two of order 16 |

## Degree four

Move the unique order-2 branch point to infinity. A Kummer model has a monic squarefree sextic `A` cutting out its six geometric order-4 branch points; each finite prime dividing `A` occurs in the quartic radicand with exponent 1 or 3. Choose the exponents so the total degree is 2 modulo 4, and include all four constant twists. The quadratic quotient is `w²=tA`, with `t` the twist. The leading coefficient is fixed to 1 in `A`, not in the quartic radicand. Translation sets the sextic's degree-five coefficient to zero, since 6 is nonzero modulo 5.

To rule out 80 or more points, keep only sextics with a quadratic twist having at least 40 points. Two field encodings traverse every normalized sextic, agree on 50,692 squarefree candidates and 361,408 admissible tested quartic models, and find none with 80 points. Finite unramified fibres have four or zero points, a rational order-4 branch contributes one, and infinity has two or zero according to the squareclass of `t`. The second replay also solves the finite fourth-power equations literally.

## Degree eight

All four geometric branch points have order 8. If there are at least three rational branch points normalize three to 0, 1 and infinity; if two, normalize them to 0 and infinity; if one, move it to infinity. If none are rational, choose a rational infinity outside the branch set. All finite branch exponents are odd. Include all eight twists and enforce the corresponding exponent at infinity. A single degree-four closed place cannot by itself give the required exponent sum modulo eight.

| Closed branch degrees | Maximum |
|---|---:|
| 1,1,1,1 | 84 |
| 1,1,2 | 58 |
| 1,3 | 65 |
| 2,2 | 80 |

The two field encodings agree on the full histograms. For the witness `y^8=x(x−1)(x−2)^3`, the four rational branch points contribute one each on the normalization. A direct finite-field check gives ten split unramified rational fibres, contributing 80 more. Riemann–Hurwitz gives genus seven. We make no priority claim for attaining the already-known 84-point lower bound.

## Degree sixteen: descent, not a base-field Kummer assumption

Here an irreducible quadratic is the order-16 branch divisor and the order-8 branch point is rational. Put the latter at infinity. By an affine change of coordinates use conjugate finite branch points `v,-v` with `v²=u`, `u` nonsquare in F₂₅. Over F₆₂₅, choose a primitive 16th root `zeta`. Frobenius acts on it by the ninth power, so the conjugate order-16 exponents, after choosing a generator, are 1 and 9. The geometric cover can be written

```text
y^16 = f = (x-v)(x+v)^9.
```

The semilinear constant-field descent sends `v -> -v` and `y -> y^9/(x+v)^5`. It squares to the identity over the quadratic constants and commutes with the deck group. Every base-field form of this geometric cover changes the Frobenius descent by a deck transformation, as these are exactly its automorphisms over the line. For a finite rational x, the rational-point condition is therefore

```text
y^25 = zeta^j · y^9/(x+v)^5
(x+v)^39 = zeta^j
```

for one fixed twist j (the choice of its sign only relabels the twists). The second equality uses `(x+v)^25=x-v`. Thus every finite split fibre belongs to one of the at most sixteen bins of the explicit map `x -> (x+v)^39`. The biggest bin is five in both independent field representations, and infinity contributes at most two points. The resulting upper bound is `5·16+2=82`.

## Wild corollary using the earlier unrestricted bound

This paragraph is not needed for the tame theorem. If a genus-seven curve over F₂₅ has an F₂₅-defined automorphism of order 5, its quotient genus is 1 and the degree-five cover has exactly one geometric ramification point, rational with lower jump 2. Indeed, wild Riemann–Hurwitz is `12=5(2b−2)+4 sum (jump+1)·deg(place)`; reduction modulo 4 forces odd quotient genus b, and the remaining sum is 3. The orbits then give `N_r(C) ≡ 1 (mod 5)` for every r.

Consequently 85 points is impossible for such a curve already at r=1. In the [earlier 84–86 bound and remaining 86-point Weil types](../genus7-f25-86-four-types/), the two possible 86-point types have 454 and 434 points over F₆₂₅, both 4 modulo 5, ruling out that case too. Thus **using that earlier computer-assisted bound and classification**, a wild cyclic cover cannot exceed 84 either. The tame theorem above does not need the unrestricted range, although it uses the separate cyclic-cubic-elliptic result.

## Replay

Run `bash run.sh` with a C++20 compiler and Python 3. The code compares the fields F5[u]/(u²−2) and F5[w]/(w²−3); the degree-16 check uses the further quadratic extension in each. All outputs are integer or exact finite-field calculations. Counts refer to normalized models, not distinct curve isomorphism classes. No data download is required.

Related: [known 84-point lower bound](https://manypoints.org/Details.aspx?g=7&q=25), [Howe's genus-seven constructions](https://arxiv.org/abs/1609.01838), and the [previous elementary-abelian 2-cover result](../genus7-f25-2-covers/).

Prepared with AI assistance. Not externally peer reviewed.
