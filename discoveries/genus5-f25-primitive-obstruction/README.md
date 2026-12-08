# The 72-point genus-five candidate over F25 needs a primitive map

This extends the [Galois obstruction](../genus5-f25-galois-obstruction/). The last possible 72-point real Weil polynomial is (X+6)(X+10)⁴, as recorded by [manYPoints](https://manypoints.org/Details.aspx?g=5&q=25). It requires a degree-four map to a trace −6 ordinary elliptic curve E over F₂₅. **That map cannot factor into two degree-two maps, even geometrically.** A primitive map with geometric monodromy A₄ or S₄ is still possible; the overall maximum remains 71–72.

## Reduction

The [earlier proof](../genus5-f25-galois-obstruction/) obtains the degree-four map using the reduced resultant method of [Howe–Lauter, Propositions 2.5 and 2.8](https://arxiv.org/abs/1202.6308), and excludes geometrically Galois maps. A separable imprimitive nongalois degree-four map then has geometric permutation group D₄ of order eight. Its normalizer in S₄ is D₄ itself (it is a Sylow 2-subgroup with three conjugates), so the arithmetic group is the same and the block system descends. Thus any factorization produces a double cover C→D and another double cover D→E over F₂₅.

The intermediate D has genus at most three by Riemann–Hurwitz. If its genus is one, it is isogenous to E and has 32 points, so a double cover cannot reach 72. Pullback injects the intermediate Jacobian into the final Jacobian up to isogeny. Its real Weil polynomial is therefore (X+6)(X+10)^(g(D)−1); it has **42 points if genus two**, **52 if genus three**.

## 1. Genus-two intermediate: all Riemann–Roch sections

D→E is branched in degree two. After translation on E its square-root line bundle is represented by the origin, so its function is c(x−a) for a constant square class c. Enumerating the short Weierstrass models of E (modulo coordinate scaling), the branch parameter a, and the two twists gives four explicit 42-point hyperelliptic models for D: with z²=c(x−a), substitute x=a+z²/c into E's equation. The branch parameter is kept only when its geometric fiber is reduced. In each case #D(F₆₂₅)=590, as required by the Weil polynomial.

For any genus-five double cover of D the branch divisor has degree four and its square-root line bundle has degree two. Every such class has an effective F₂₅ divisor representative A by Riemann–Roch. Except for the canonical class, it has exactly one effective representative; otherwise a degree-two pencil would be another hyperelliptic pencil. Enumerate unordered pairs of rational points allowing repetition and pairs of nonrational F₆₂₅ points conjugate over F₂₅. Replace all hyperelliptic fibers by the single representative at infinity. This yields 1,152 classes per model.

For a representative A, let u(z) be the polynomial whose roots are its finite projected z-coordinates, with their multiplicities; it has degree m at most two. Any section in L(2A), viewed as a function f with poles bounded by 2A, can be written as (n(z)+b(z)y)/u(z)², with deg n≤4 and deg b≤1: the numerator is regular off infinity and has pole order at most four at either infinity of the sextic model. At each finite point above a root of u the numerator must vanish to order at least 2v(u)−2mult_A. At each infinity use the local coordinate t=1/z and impose the corresponding first 4−2m−2mult_A coefficients of t⁴ times the numerator to be zero. Write the resulting linear conditions over F₂₅ (split extension coordinates if necessary). Their nullspace has dimension exactly three, also checked at every divisor.

For each nullspace enumerate its 651 projective sections and both constant twists. At a rational point, odd valuation contributes one normalized point; even valuation contributes 1 plus the quadratic character of the leading unit. Dividing by u² or regularizing by t⁴ does not change either parity or the leading square class. Evaluate local power series exactly, with t=z−z₀ at an unramified finite point, t=y at ramification, and t=1/z at infinity. The checked horizon of coefficients includes every possible vanishing order, since the numerator's total pole degree is at most eight. The scan includes sections of degenerate branch type, which only enlarges the set of point counts checked.

Across **5,999,616** sections with twists, 4,708 yield 84 points, corresponding to split covers (a geometrically connected genus-at-most-five cover cannot exceed 76 by Hasse–Weil). The largest point count below 84 is **68**. In particular there is no 72-point cover.

## 2. Genus-three intermediate: the other D₄ quotient

Now C→D is unramified. Write the Galois closure Z with D₄=〈r,s〉, r of order four, and choose labels so C=Z/〈s〉 and D=Z/〈r²,s〉. Over D the Galois closure is a compositum of the original unramified cover and its conjugate, so is unramified. Inertia over E at all four branch points of D/E consists of reflections of the other class, r s and r³s. Put E′=Z/〈r²,r s〉 and Y=Z/〈r s〉. Then E′→E is unramified quadratic, E′ has 32 points, and Y→E′ is quadratic, branched in degree four. The nontrivial translation T on E′ swaps the branch sets of the two conjugate quadratic covers of E′, and they are disjoint: an inertia group in Z/E′ is just one of the two distinct reflection subgroups.

For completeness, on ℓ-adic H¹ of Z (ℓ different from 2 and 5), the invariants under 〈s〉 have the same one-dimensional-character contribution as the invariants under 〈r²,s〉, plus one copy of the multiplicity space of the two-dimensional irreducible representation. The same difference occurs between invariants under 〈r s〉 and 〈r²,r s〉. All actions commute with field Frobenius. Hence the Frobenius traces of H¹(C)−H¹(D) and H¹(Y)−H¹(E′) agree. This forces **#Y(F₂₅)=72−52+32=52**.

Enumerate E′ as before. For a quadratic cover of E′ branched in degree four, its square-root line bundle has degree two and is represented by O+R. Translating on E′ changes its degree-two class by 2E′(F₂₅), so only a set of coset representatives R is needed. If R=O, use the basis 1,x,y,x² for L(4O). Otherwise use 1,x,u,u² with u=(y+y_R)/(x−x_R). That function has simple poles at O and R, and no other poles (including when R is two-torsion). These four independent functions span L(2O+2R) by Riemann–Roch. Test all 16,276 projective sections, choosing the twist with 52 points whenever one exists.

The count for the original C above E=E′/〈T〉 does not require equations on the quotient:
- At a split rational fiber of E′→E, pair P and P+T in E′(F₂₅). The number of choices is the product of the two quadratic fiber counts for Y.
- At an inert rational fiber, P in E′(F₆₂₅) satisfies Fr(P)=P+T. The choices correspond to one Y-point above P fixed by Fr², with its partner determined by Fr, so use the F₆₂₅ fiber count for Y.

These statements follow by identifying Z over E′ with the fiber product of Y and its translate by T. The descent to C swaps the factors, possibly composed with simultaneous sign changes; the two reflections outside 〈r²,r s〉 are conjugate over the base, so yield identical counts. For disjoint branches all fiber counts above apply also at a branch point. Consequently it is enough to keep an **overcounted** list allowing branch overlaps until a candidate reaches 72; then rule it out if a shared branch is actually found.

The 52-point Y filter yields 33 (section, T) cases in the chosen coordinates. The only two provisional counts at least 72 are 82, and each has two explicit pairs of rational branch points exchanged by T. Those cases violate disjointness and are discarded. Even if all remaining overlaps at nonrational points are ignored, the remaining counts are at most **64**. This excludes the genus-three intermediate.

## Replay and scope

Run `bash run.sh` with Python 3 and NumPy. Field arithmetic, local orders, square classes and counts are exact. The whole computation runs in two different polynomial presentations of F₂₅ with matching outcome counts. The displayed coordinate witnesses differ between field presentations. [Reference output](reference.txt) records the primary replay. This is an AI-assisted scoped result, not externally peer reviewed; it does not decide whether a primitive degree-four cover exists.
