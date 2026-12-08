# An elliptic quotient obstruction to two genus-five S₄ signatures

**Result.** The geometric inertia signatures `(1,0,2,1)` and `(2,1,2,0)` are impossible in the S₄ case of the [71–72 point problem for genus five over F25](https://manypoints.org/Details.aspx?g=5&q=25). The entries list transpositions, double transpositions, 3-cycles and 4-cycles. This does not yet determine the maximum.

The key new test compares two descriptions of the same possible involution of the genus-four cubic resolvent. The polarization would force its quotient to be an elliptic curve of trace **+2**, but the explicit covers give trace **−6**.

## 1. Enumerating the sign and cubic covers

Use the [ramification reduction](../genus5-f25-s4-ramification/) and [Prym rationality restriction](../genus5-f25-s4-prym-torsion/). Write E for the elliptic base of trace −6, Z for the closure, W=Z/A₄, X=Z/V₄, and R=Z/D₈. The sign curve W has genus two and the cubic resolvent R has genus four. As the double cover Y→R is ramified in both signatures, the four-dimensional maximal Prym forces full rational J(R)[2], and hence full E[2]. On J(R), Θ=(F+V−2)/4 is an integral Rosati-symmetric endomorphism by the [previous gluing argument](../genus5-f25-s4-maximal-gluing/).

The sign involution τ on W has two geometric fixed points. Its involution on the hyperelliptic line has two fixed points. Above a fixed point of that line the lift cannot have a Weierstrass point, since its local derivative there would square to −1 instead of 1. Therefore at one fixed point of the line the two points above are fixed by τ, and at the other they are exchanged. These two points of the line are individually rational. The even sextic model
[
 W:y^2=d+cx^2+bx^4+ax^6,qquad 	au(x,y)=(-x,y)
]
places the τ-fixed points at x=0. The sign of d records whether they are rational or conjugate. For (1,0,2,1) both are necessarily rational. In the second signature they can be rational or conjugate. E has equation y²=d+cs+bs²+as³, with s=x². We keep only smooth models of the required trace with three rational roots of this cubic. Scaling by rational nonzero constants in x and y gives the normalization in the code.

Let ι be the hyperelliptic involution, and σ=ιτ. The complementary elliptic quotient π:W→E' has u=1/x², v=y/x³, and O' its point at infinity. Denote by w its trace. Each of the two 3-cycle places on E must split in W over its residue field: the two required cubic ramification weights are opposite, and the cube roots of unity are rational. The signed degree-zero branch divisor on W is D=P₁+P₂−Q₁−Q₂, where Pᵢ=τQᵢ. Treat two rational places or a single quadratic place, with Frobenius preserving the chosen weights. For Tᵢ=π(Pᵢ), the class of D is π*(T₁+T₂−2O'); this follows by comparing each pullback with the divisor of (x−x(Qᵢ))/x, or 1/x for the pair at infinity. An isogeny of 2-power degree splits J(W) into E and E', and E(F25) has order 32. The possible rational Kummer twists are therefore exhausted by points S in E'(F25) with [3]S=T₁+T₂, together with the three constant classes. In the equation z³=f, f is the inverse of the product of the two functions (x−x(Qᵢ))/x times π*(the Miller function for [3]S divided by the Miller function for adding T₁ to T₂), scaled by the chosen constant. The rational lift of τ must use z↦h/z with h³=f·τ(f). In the scan this cube-class condition is tested at an unbranched rational τ-pair. The local leading coefficient has the correct cube class even for a valuation that is a nonzero multiple of three.

The profile enumeration gives necessary first and second Frobenius traces p₁,p₂ for the real dimension-three complement to E in J(R), along with w and rationality of the branches. For each cubic extension, X₁=32−w−2p₁ and X₂=690−w²−2p₂. The scan tests exact counts over F25 and F625; 76 labeled cases meet these first two counts across the union of the signatures in each field presentation. Some are isomorphic. The following further filters leave eight labels:

1. Enumerate the monic integral cubic for the complementary Θ roots in [−3,2], using p₁,p₂ to fix the first two coefficients and checking the remaining constant exactly. A resultant-one separation of its factors, including the Θ root −2 of the base E, would split the polarization. For isolated maximal factors, rational torsion and the order of the complement also give the [maximal elliptic gluing obstruction](../genus5-f25-s4-maximal-gluing/).
2. Count X over F25³ and match the third trace from each remaining cubic, by the Newton identities. For quadratic branch places, the product (x−x(Q₁))(x−x(Q₂)) is already rational, so evaluation over the cubic extension does not require either quadratic point to embed in it.

The eight labels have w=−6 and X₁,X₂,X₃=(58,802,14506), and the complementary Θ factor is `u(u+2)²`. Thus the full real Weil polynomial of R is **(T−2)(T+6)³**. All two 3-cycle places in the survivors are rational.

## 2. The forced involution has the wrong quotient

Let A⊂J(R) be the trace +2 elliptic subvariety and B its polarization-orthogonal complement. Then Θ+2 acts by 2 on A and 0 on B. In particular A∩B is contained in A[2]. The restriction of the principal polarization to A is a multiple m of the canonical elliptic polarization, with kernel A∩B of order m². Thus m divides 2. Degree 1 is impossible because it splits the Jacobian polarization. Consequently m=2, and the adjoint of the inclusion A→J(R), composed with the Abel–Jacobi map, gives a degree-two morphism R→A (see the polarization and degree arguments in [Howe–Lauter](https://arxiv.org/abs/math/0207101)). An Abel–Jacobi base point exists since R has 42 rational points. The deck involution j is rational.

Let r:R→E denote the cubic map. The sum of r and r∘j is constant: on Jacobians the invariant part of j factors through A, and Hom(A,E)=0 because the two elliptic traces differ. Thus j covers an involution t−P of E. It must preserve the two 3-cycle branch places and separately the two transposition-type places of R→E. For a pair P,Q, the possible t values are P+Q from swapping, and 2P only if 2P=2Q from fixing both. Checking these two branch pairs in all eight labels gives t=O only. It follows that j covers inversion on E.

But the explicit cubic also has an involution over inversion of E. In the survivors x(Q₂)=−x(Q₁) is finite, so the two Kummer ratios have product (x²−x(Q₁)²)/x²; it is invariant under σ. The other factors come from E' and are invariant as well. Hence σ lifts by fixing z, commutes with the cubic deck transformations, and commutes with the lift of τ: σ(h)/h is a cube root of unity and must be 1 because σ has order two and fixes the constants. It induces an involution on R over inversion of E. There is at most one such lift to R, since the degree-three cover R→E has geometric S₃ closure and no nonidentity E-automorphism. So this involution must be j.

Write U=X/σ. It is cyclic cubic over E', ramified at two opposite points distinct from the 2-torsion, and has genus three. The involution τ above inversion on E' fixes exactly one point over each of the four 2-torsion points: on each unramified triple of points it acts as a reflection, not as a commuting rotation. There are no other fixed points, so R/j=U/τ has genus one by Riemann–Hurwitz. By the characters of the S₃ cover U→P¹, its trace is (26−w−#U(F25))/2. The exact counts give #U(F25)=44 in every case; with w=−6 the trace is **−6**, contradicting the necessary +2. This rules out both signatures.

## Reproduction and scope

Run the standard-library finite-field scripts with Python 3; the exact real-root and resultant checks in verification.py use SymPy.

```sh
for d in 2 3; do
  python3 two.py "$d" > "two$d.txt"
  python3 verification.py "$d" > "final$d.txt"
  python3 symmetry.py "$d"
  python3 quotient.py "$d"
done
```

The two arithmetic presentations use different nonsquares for F25. Marginal and third counts agree, and the branch-symmetry and elliptic-quotient checks agree. The logs record labels, not a claimed isomorphism census. This AI-assisted computer-aided result has not been externally peer reviewed.
