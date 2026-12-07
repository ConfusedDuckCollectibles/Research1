# No genus-four curve over F101 has exactly 177 rational points

The previous searches left **176, 177 or 178** as candidates for the unrestricted maximum. A new rational-involution argument and exhaustive double-cover count exclude **177**. The exact maximum is therefore **either 176 or 178**. A curve with 176 points is already known; the six remaining polarization classes that could realize 178 are not decided here.

## 1. A rational involution is forced

The [177-point reduction](../bielliptic/) leaves only the real Weil polynomial (T+17)(T+19)²(T+20). Suppose it comes from the Jacobian J of a smooth genus-four curve C. Write E_t for an elliptic curve of Frobenius trace −t. Let A and B be the complementary abelian subvarieties of J in the isogeny types E₁₉² and E₁₇×E₂₀. On A, F+V is −19; on B its minimal polynomial divides (T+17)(T+20). Hence on their intersection the latter polynomial evaluates to (−19+17)(−19+20)=−2, so the intersection is killed by 2. The kernel of A×B→J is the graph of this intersection with opposite signs.

Act by −1 on A and +1 on B. This preserves the product of the restricted polarizations (there are no cross homomorphisms between the two isogeny types) and fixes every point of the kernel as a group scheme. Thus it descends to a rational polarized involution on J. It is not ±1. By [strong Torelli](https://arxiv.org/abs/1202.6308), one of its two signs comes from an involution of C. The lift is rational by faithfulness of the curve action on its Jacobian and uniqueness after fixing the sign. In either sign, the invariant part has dimension two, so the quotient has genus two with Jacobian isogenous to either E₁₉² or E₁₇×E₂₀. The [previous double-cover calculation](../pure178/double-cover/) established that the first type has maximum 174 for degree-two genus-four covers. It remains to handle the mixed quotient.

## 2. All mixed genus-two bases

A genus-two curve D with mixed type E₁₇×E₂₀ has 139 points over F101 and 9,917 over F101². Its Jacobian has 119×122=14,518 rational points. The elliptic gluing lemma (Howe–Lauter, Proposition 2.5 and the reduced-resultant bound in the cited paper) gives a map D→E₂₀ of degree dividing three; its degree is three by genus. The [elliptic enumeration](../bielliptic/curves.py) finds one trace −20 isomorphism class, E₂₀:v²=u³+8u.

As in the [hyperelliptic triple-cover argument](../hyperelliptic-triple-cover/), hyperelliptic negation descends to an elliptic involution, giving a cubic rational function on the quotient lines. A nonexceptional target branch fiber contributes three source branch points, an exceptional fiber only one. There are six source branch points, so exactly three of the four elliptic branch fibers must be exceptional. The remaining branch point is rational (it is unique). A translate of E₂₀ defined over F101 makes the exceptional rational branch point the point at infinity: the involution fixed-point orbit has two rational points because one rational fixed point makes it a translate of E₂₀[2], which has exactly two rational points. More explicitly, the unique nonexceptional branch point is rational and its unique lift to E₂₀ is also rational, so one can first move that lift to O and then translate by the nonzero rational 2-torsion to move the other rational branch point to O.

The resulting cubic quotient map has a triple pole, or a double pole and a simple pole, and is respectively x³+c x+b or x+b+c/x+d/x² with d≠0. Both other exceptional branch points lie over the irreducible quadratic u²+8. Thus there are no repeated fibers over finite rational branch values. The parity of the 139-point count forces an odd number of rational branch points of D; exactly one is above ∞ and the other rational branch fiber is a separable cubic, hence has 0, 1 or 3 rational preimages. Therefore it has none. The exact character score is 37, which gives 139 points, with the same local conventions as in the cited triple-cover calculation.

We enumerate both normal forms, test the rational-point score, and require the discriminant of R(x)−u to vanish modulo u²+8 in its cubic numerator. Taking the odd-multiplicity factors of the pullback polynomial then gives four degree-five models, allowing repetitions. A second enumeration applies the discriminant test first using direct arithmetic in F101[u]/(u²+8). It produces the same four parameter tuples. Direct checks give the stated two point counts for all four, determining the mixed Weil polynomial.

## 3. All double covers of those bases

On each model, choose a split unramified fiber at ∞ and normalize its sextic to be monic. Denote the two rational points at infinity by P₀,P₁. A smooth degree-two cover of genus four in odd characteristic is described by a degree-one line bundle L, a projective section of 2L with reduced branch divisor of degree two, and one of two constant square classes. We enumerate **all** degree-one L, without assuming the Jacobian has odd order. Every L+P₀ has a unique effective degree-two representative D except for the canonical class. That case gives L=P₁; 2P₁ is noncanonical (P₁ is unramified), and has only its nonreduced effective representative, so it cannot yield a genus-four cover.

The 14,517 noncanonical representatives include rational pairs (including noncanonical double points) and degree-two closed points. For a finite part specified by u and y≡v mod u, write sections as (A+B y)/u² and impose the conditions in the [earlier cover algorithm](../pure178/double-cover/). At an unramified finite point use the square-root lift modulo the square of the corresponding factor of u. At a ramified point the denominator has order four, so upon allowing a pole of order at most two the linear conditions are A(w)=B(w)=0 at its x-coordinate w; this includes the degree-two ramified orbit. At a rational ramification point w, y is a parameter and the leading term of x−w is y²/F′(w); using this rule gives the correct local quadratic character.

Two representatives give a pencil rather than a line. Including every projective section gives **14,719 checks per model**, and each value also checks the other constant square class by absolute value. The computation allows nonreduced branch divisors (a superset), but excludes constant square classes with score ±139. A nonconstant unramified cover has genus three and at most 162 points by Weil, so it cannot raise the maximum. Two different rational infinity fibers and both local character checks yield the same maximum **176** for every base. This excludes the mixed quotient at 177 and hence excludes 177 altogether.

The [witness check](witness.txt) certifies a smooth genus-four double cover of one of the mixed bases attaining 176. The squared function can be taken as 2(A+B y) using the displayed A and B, since 2 is nonsquare and the original score is −37. The covering branch consists of the two displayed points, so the normalized curve is geometrically connected and has genus four.

## Replay

```sh
c++ -O3 -std=c++17 triples.cpp -o triples
./triples > all.txt
python3 bases.py | diff - bases.txt
./triples --discriminant | diff - independent.txt
sed 's/^.*: //' bases.txt > models.txt
c++ -O3 -std=c++17 cover.cpp -o cover
./cover < models.txt | diff - cover-out.txt
./cover --second < models.txt | diff - second.txt
python3 verify.py | diff - witness.txt
```

Python checks use SymPy. See the parent notes for the other 177 exclusions and the remaining 178 cases. This proof has not been externally peer reviewed.
