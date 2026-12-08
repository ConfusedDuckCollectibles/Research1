# The one-3-cycle, two-4-cycle S₄ case cannot reach 72 points over F₂₅

The geometric S₄ inertia signature (0,0,1,2) is impossible for a 72-point genus-five curve over F₂₅. The [previous signature test](../genus5-f25-s4-ramification/) forced its sign quotient and cubic-resolvent Weil polynomials. We now enumerate the sign quotient and the relevant cyclic cubic extensions. The required quadratic-extension point count is **794**; the candidates surviving the rational count have **698, 734, or 770**. This does not settle the [71–72 point gap](https://manypoints.org/Details.aspx?g=5&q=25).

## 1. The required intermediate curves

Retain the notation Z for the S₄ closure, E for its elliptic base, W=Z/A₄ for the sign double cover, R=Z/D₈ for the cubic resolvent, and X=Z/V₄ for the full S₃ resolvent. The surviving arithmetic profile has:
- W genus two, with real Frobenius polynomial (T+6)(T−4); W→E is a double cover branched at a pair of quadratic conjugates.
- The real Frobenius polynomial of the non-E summand of R is (T+6)(T+2).
- X→W is a cyclic triple cover, branched at exactly two rational points P and Q exchanged by the involution τ of W/E. They lie above the unique 3-cycle branch point, which splits in W. The two order-four inertia groups project to order two in S₃ and add no branch points to X→W.

The regular representation of S₃ is the trivial character, the sign, and two copies of the two-dimensional standard representation. Thus #X_j = #W_j−2(#E_j−#R_j). The elliptic pair of real trace u contributes second-extension trace u²−50. With E_1=32 and E_2=640 we obtain W_1=28, W_2=674, and **X_1=44, X_2=794**.

## 2. Exhaust all W with the required double map

Let ι be the hyperelliptic involution of W. The induced involution of τ on the hyperelliptic line has two geometric fixed points. Neither can be a branch point of the hyperelliptic cover: otherwise both τ and ι fix a geometric point of W, giving a noncyclic tame point stabilizer. Since τ has two geometric fixed points, precisely one of the two fixed fibers is fixed pointwise and the other is exchanged. The two fixed line points are individually rational because Frobenius preserves this distinction.

Choose x so that the fixed fiber is above 0 and the exchanged one above infinity. Then τ acts by (x,y)↦(−x,y) and W has an even sextic equation y²=f(x²), with f(U)=aU³+bU²+cU+d, a and d nonzero. In particular, d must be nonsquare for the two ramification points of W→E to be conjugate. The elliptic quotients by τ and ιτ have equations y²=f(U) and v²=U f(U), respectively. The first must have 32 rational points and the second 22. The latter follows from the trace +4 remaining in W's polynomial; the involutions give complementary elliptic eigenspaces of H¹(W).

Normalize a to 1 or one fixed nonsquare by scaling y. Retain one representative under x-scaling by testing all square rescalings of U, with the corresponding y-rescaling giving the same a. There are **1,254** normalized equations; **60** pass the first elliptic count, and **8** pass both and are squarefree. This is a coverage reduction, not a full isomorphism test. Each such W has 28 rational points in 14 τ-orbits of admissible P,Q.

## 3. Exhaust cubic Kummer classes without constructing a Jacobian

The map on Jacobians J(W)→E is the norm, and its connected kernel is the complementary elliptic curve up to isogeny. Here the norm kernel is connected: pullback of line bundles from E has trivial kernel because a nontrivial element in its kernel would give a degree-two étale cover of E through which the branched degree-two map factors. Dualize the injective pullback. The norm of P−Q is zero. The kernel has 22 rational points, so **22(P−Q) is principal**. A rational function u with this divisor exists over F₂₅ (the one-dimensional space of functions with this divisor bound is defined over F₂₅).

The field contains the cube roots of unity. Since 22≡1 mod 3, u represents the branch weights 1,2 at P,Q. The group J(W)(F₂₅) has order 32·22=704, prime to three. Consequently all cubic Kummer extensions with these two weights are z³=c u, up to cubes, for the three classes of constants c. Indeed, the ratio of any two functions with equal weights has divisor a multiple of three; its divided divisor is a rational 3-torsion class, hence principal. Inverting swaps the two weights and does not change the cover. We do not even require S₃ descent in the count: we eliminate every cyclic extension having the necessary counts.

For a finite non-Weierstrass point Q=(q,y_Q), construct u=(A(x)+B(x)y)/(x−q)²², with deg A≤22 and deg B≤19. Impose order-22 zeros of the numerator at P and at the hyperelliptic conjugate of Q, using Taylor coefficients in the parameter x−x(P) or x−q. This makes the divisor exactly 22(P−Q): the denominator has order 22 at Q and at its hyperelliptic conjugate, while the two numerator vanishing conditions exhaust its possible zeros. At infinity, use the polynomial numerator alone and impose the analogous Laurent vanishing. For finite Weierstrass P,Q one can use ((x−x(P))/(x−q))¹¹, because each linear factor vanishes with order two. The code evaluates normalized local units at apparent cancellations and counts one point at each ramified fiber; elsewhere a nonzero cube gives three points and a noncube zero.

Of 8·14·3=336 equations with twists, **12** yield 44 points. Their quadratic-extension counts are 698, 734, 770, four models each. None has 794.

## Reproduction and scope

Run `python3 extension.py 2 22`, `python3 extension.py 3 22`, `python3 extension.py 2 44`, and `python3 extension.py 3 44`. The first argument chooses one of two distinct nonsquare quadratic presentations of F₂₅; the second chooses divisor multiplier 22 or 44. Multiplier 44 represents the inverse weights up to cubes, giving an independent linear-algebra calculation with twice the pole order. Counts also compare explicit cube-root multiplicities against the cube test. All four runs agree on the full first-count histogram and the surviving second-count histogram; see `results.txt`. The result is not externally peer reviewed. Other S₄ signatures and the remaining constant-A₄ branch are not excluded here.
