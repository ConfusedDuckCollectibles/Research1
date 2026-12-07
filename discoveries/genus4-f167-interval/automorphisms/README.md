# The 266-point candidate has no extra geometric automorphisms

Any smooth genus-four curve over F167 attaining the remaining target of 266 points has **trivial geometric automorphism group if nonhyperelliptic**, and only the **hyperelliptic involution if hyperelliptic**. In the latter case the ten branch points fall into **two Frobenius orbits of length five**. This is a restriction on a possible curve, not a proof of nonexistence.

## The endomorphism field

The [point-count reduction](../) leaves the square of the real quadratic type Q(T)=T²+49T+599. Its ordinary simple surface has Weil polynomial

    W(X) = X^4 + 49X^3 + 933X^2 + 8183X + 27889.

Write F=Q(w), w²−w−1=0; put u=w−25 and K=F(π) with π²−uπ+167=0. The relative discriminant element D=−49w−42 has norm 1421=7²·29. The prime 7 is inert in F. At the two different primes over 29, D vanishes at exactly one. Hence its ideal is squarefree, the relative equation order is maximal, and the relative discriminant ideal is not preserved by the nontrivial automorphism of F. Thus K is not Galois over Q and F is its only quadratic subfield. The only roots of unity in K are ±1: a nontrivial cyclotomic subfield of a quartic field would either be an imaginary quadratic field or be Galois of degree four.

For every positive n, Q(πⁿ)=K. Otherwise πⁿ would be real, implying (π/π̄)ⁿ=1, impossible because the two conjugate Frobenius factors have different 167-adic valuations at an ordinary place. Thus the simple surface stays simple with the same endomorphism algebra over every finite extension ([Honda–Tate and the ordinary Deligne description](https://arxiv.org/abs/math/0607515)), and the geometric rational endomorphism algebra of its square is M₂(K), already defined over F167. Endomorphisms themselves descend as well: every geometric endomorphism commutes with Frobenius. The action of curve automorphisms on the Jacobian is faithful, so a geometric curve automorphism has all its Frobenius conjugates equal and is defined over F167.

## Odd automorphisms

A prime-order element of odd order ℓ=167 or 83 cannot occur in GL₂(K): a primitive ℓth root of unity would have degree at most 8 over Q. For any other odd prime ℓ, an F167-rational automorphism of order ℓ cannot fix a rational point: its derivative there must have order ℓ by tame local linearization, but F167* has order 166. The action on rational points would then be free, so ℓ would divide 266, leaving 7 or 19. Neither is possible in GL₂(K). Their cyclotomic fields have only one quadratic subfield apiece and neither is F. Their intersection with K is consequently Q (their degrees intersect 4 only in 1 or 2). A primitive root therefore has degree 6 or 18 over K, greater than 2. By Cauchy's theorem the automorphism group is a 2-group.

## Involutions and the hyperelliptic branch set

A nonhyperelliptic involution would have a genus-two quotient. Its rational Jacobian factor has the type Q by simplicity; the quotient would have 217 points. The [complete genus-two quotient scan](../) includes **all four** 217-point quotient classes and all their double covers; none reaches 266. Genus one is impossible by simplicity and genus three by Riemann–Hurwitz. A genus-zero quotient is precisely the hyperelliptic involution, and is unique if present.

In the hyperelliptic case there are no rational branch points. A fiber over a rational point of the quotient contributes an even count except at a rational branch point, so the number of rational branch points is even. Two rational branch points would give nonzero rational two-torsion by taking the difference of their Weierstrass points, whereas #J(F167)=W(1)²=37055² is odd. Any larger 2-group with only one involution contains an element of order four (any element outside that involution has order at least four). Such an element would act freely on all rational points because its square is the hyperelliptic involution and the latter has no rational fixed point. This contradicts 4 not dividing 266.

Over F₂, W reduces to the irreducible fifth cyclotomic polynomial. W annihilates Frobenius even on the square isogeny type, hence Frobenius on J[2] has order five. In the hyperelliptic model, the branch permutation acts faithfully on even subsets modulo complements and gives exactly the action on J[2]. (A permutation fixing every class of two-element subsets fixes the pairs themselves, because their complements have size eight.) The branch permutation thus has order five and no fixed point; it is two five-cycles.

Run `python3 invariants.py` with SymPy. The script recomputes the field and Frobenius invariants using exact integer and finite-field polynomial arithmetic. No claim about whether the remaining mainly asymmetric principally polarized abelian varieties are Jacobians is made.
