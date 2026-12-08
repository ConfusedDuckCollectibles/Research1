# Cubic-resolvent restrictions for the 72-point genus-five candidate over F₂₅

We narrow the possible primitive degree-four maps in the [71–72 point problem](https://manypoints.org/Details.aspx?g=5&q=25). Geometric monodromy A₄ with arithmetic monodromy S₄ cannot occur. If both groups are A₄, the two- and three-branch cubic resolvents have only one possible Weil polynomial each among the enumerated candidates. The four-branch case also has a 2-torsion and point-count restriction. This does **not** close the 71–72 gap.

## Setup and the constant group requirement

The [earlier reductions](../genus5-f25-primitive-obstruction/) force a separable degree-four map C→E with primitive geometric monodromy. Here E has trace −6, and H¹(C) is H¹(E) plus eight maximal eigenvalues −5.

If the geometric group is A₄ and the arithmetic group is S₄, Frobenius at each unramified rational point is odd, hence has at most two fixed letters. At any ramified rational point, geometric inertia is a nonidentity cyclic subgroup of A₄ (the characteristic is 5); it has at most two orbits on four letters. Each rational fiber thus has at most two rational points. This gives #C≤64, excluding the mixed-group case.

Suppose from now on the group is the constant A₄. Write Z for the Galois closure, X=Z/V₄ for the cyclic cubic resolvent, and Y=Z/U for any order-two U in V₄. The possible tame inertia types are double transpositions and 3-cycles, each contributing two to the different of C/E. Therefore there are four geometric branch points, with a of the first kind and b of the second, a+b=4. The genus of X is b+1. The cases b=0 and b=1 cannot occur: an unramified constant cubic cover is a degree-three isogeny after choosing an origin and requires 3 | #X, but #X=#E=32; one geometric Kummer branch point is impossible by the degree-zero divisor condition. Here the field contains the cube roots of unity.

The three one-dimensional representations of A₄ are invariant under V₄ and U; neither nontrivial character is invariant under a subgroup of order three. The three-dimensional standard representation has one invariant under U and one under a subgroup of order three, and none under V₄. Thus H¹(Y)−H¹(X) has the same Frobenius action as H¹(C)−H¹(E), since C is the quotient by an order-three subgroup. The Prym of Y/X consequently has dimension four and scalar Frobenius −5. The quadratic twist Y′ of Y/X has #Y′(F₂₅)=#X(F₂₅)−40.

## The branched Prym constraints when b=2 or 3

Each double-transposition point of E lifts to three geometric points of X. Two of these points are branch points of Y/X. In particular, Y/X is branched for b<4. Pullback on Jacobians is then injective: any nontrivial kernel line bundle has order two by norm–pullback, and its associated étale double cover would factor the branched double cover. Dually the norm has connected kernel. The pullback of J(X)[2] lies in Prym[2] (norm–pullback is multiplication by two). Because Frobenius is scalar −5 on the Prym, it follows that all of J(X)[2] is rational. A necessary arithmetic test is that if P(T) is the Frobenius polynomial of X, then P(2T+1)/2^(2g(X)) is integral: the latter is the characteristic polynomial of the integral endomorphism (F−1)/2.

When b=2, we require #X≥40. When b=3, the one double-transposition base branch point must be rational, and the two branches of Y above it are rational. To see this, the decomposition group at a rational double-transposition branch lies in the normalizer of its inertia, which is V₄. Thus the fiber of X at this point splits completely. In this case #Y′≥2 and #X≥42.

### Exact cubic models and results

If b=2, the two branch weights of a Kummer representative are 1 and 2, so both points are rational. If b=3, the three weights are all 1 or all 2; replacing the generator by its inverse makes them all 1. In both cases the weighted branch divisor is a rational effective divisor B of degree three. Its cubic root line bundle is rational, of degree one, and represented by a rational point R of E. Translation sends R to O and reduces the equation to z³=cℓ, where ℓ∈L(3O)=〈1,x,y〉 and c runs through the three constant cube classes. Lines with y coefficient nonzero can be scaled to y+bx+a. Lines without a y coefficient are x+a, since constants are unbranched. A triple zero at a finite point would be a flex and give rational 3-torsion, impossible for a 32-point elliptic curve. The discriminant of the intersection cubic distinguishes a tangent from three simple branches; a vertical line branches at infinity and has either one or two finite geometric branches.

The table counts projective equations with twists before quotienting further by automorphisms. All four elliptic isomorphism classes with #E=32 appear. Exact counts over F₂₅, F₆₂₅, and, for b=3, F₁₅₆₂₅ determine the Frobenius polynomial after dividing out the known elliptic factor (by Newton identities and reciprocity). These are necessary tests; their survivors are not asserted to arise in an A₄ closure.

| b | Equations incl. twists | Pass #X filter | Pass polynomial test | Only surviving P(T), writing W=T²+6T+25 |
| --- | ---: | ---: | ---: | --- |
| 2 | 372 | 57 | 26 | W³ |
| 3 | 7,428 | 833 | 32 | (T+5)² W³ |

In particular #X must be **44** or **54**, respectively.

## Rational splitting and the four-branch case

At an unramified rational point with double-transposition Frobenius, exactly two of its three X points split on Y′, for four rational Y′ points. Identity and 3-cycle Frobenius contribute none. At a rational double-transposition branch, two points of X are ramified on Y′; the remaining one is inert or split according to whether the decomposition group upstairs is the inertia subgroup or is larger. Such a branch contributes two or four to #Y′. At a rational 3-cycle branch the decomposition group equals its inertia (the normalizer is itself), so the one X point is split on Y and inert on Y′.

Therefore for b=2 a rational double-transposition branch occurs either twice with both decomposition groups equal to inertia and no unramified double-transposition Frobenius, or not at all with exactly one such unramified Frobenius. For b=3 the unique rational double-transposition branch must have decomposition group equal to inertia, and there are exactly three unramified double-transposition Frobenius points. For b=4, Y/X is étale, #X−40 is a multiple of four, and #X≥40. A 72-point X would itself require an optimal ordinary elliptic quotient of degree dividing 4 by the same reduced-resultant argument. Its degree-three map to E factors through that optimal elliptic quotient (the ordinary part has multiplicity one); the degree would divide both 4 and 3, an impossibility for genus five. Thus the possible #X for b=4 lie in {40,44,48,52,56,60,64,68}.

The étale case also forces at least eight rational dimensions on J(X)[2]. The V₄ extension gives a rational plane W=〈a₁,a₂〉 of 2-torsion classes. For each nonzero η in W, the standard étale Prym identification P[2]=η⊥/〈η〉 is Frobenius equivariant ([Prym 2-torsion reference](https://math.univ-cotedazur.fr/u/pauly/gfour.pdf), §2). So F−1 sends η⊥ into 〈η〉. It vanishes on W⊥, which has dimension eight, by applying the condition to a₁ and a₂. In particular 256 divides #J(X)(F₂₅), a necessary filter for future searches.

## Reproduction and limits

Run `bash run.sh` with a C++17 compiler. The direct cube-root-count and discrete-log counts agree, including the full list of survivors. The direct mode also independently checks the discriminant decision by locating common roots with the derivative; a repeated root of this cubic is rational. Repeating the direct check in two distinct quadratic presentations of F₂₅ gives identical totals and survivor polynomial / rational branch profiles. This is a partial obstruction; realization or exclusion of the residual A₄ and geometric S₄ cases remains open. It has not been externally peer reviewed.
