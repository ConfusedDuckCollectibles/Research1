# The 178-point candidate over F101 cannot have four rational symmetries

A genus-four curve over F101 with 178 points would be nonhyperelliptic and its group of F101-automorphisms would have order 1 or 2. This eliminates 32 of the 69 principally polarized classes in the remaining pure Weil type. It does **not** exclude the other 37, construct a 177- or 178-point curve, or change the interval [176,178].

## 1. Modulo two and prime-order automorphisms

The [eight-type analysis](../CANDIDATE178.md) leaves only the isogeny type of E^4, where E is the elliptic curve of trace −19. Write E as y²=x³+x+35, which has 121 rational points. The ordinary Frobenius generates the full quadratic integer ring O of discriminant −43, of class number one. By Deligne's ordinary equivalence, every abelian variety of this pure type admits the rank-four torsion-free O-module description; because O is maximal and principal, the module is free. In particular the abelian variety is F101-isomorphic to E^4 without its polarization. Frobenius on 2-torsion thus has order three and no invariant vector: on each E[2] its polynomial is T²+T+1.

On a hyperelliptic genus-g curve in odd characteristic, geometric 2-torsion consists of even subsets of the 2g+2 branch points modulo complementary subsets. For 2g+2≥6 the branch permutation action is faithful, because the classes of all two-element subsets are distinct. When Frobenius has order three, all cycles have odd length 1 or 3. If there are r cycles, the invariant dimension is r−2: cyclic order three is prime to two, so invariants commute with the quotient, and the even-subset constraint is one independent equation on the r cycle indicators. Hence r=2. Two such cycles cannot cover ten points, so the genus-four curve is not hyperelliptic. For genus two of pure type E² the same argument forces two 3-cycles.

An order-three F101-automorphism of a curve cannot have a rational fixed point: its faithful tame action on the tangent line at a rational fixed point would require an element of order three in F101*. Its rational-point orbits would all have length three, inconsistent with 178. This also excludes polarized classes whose rational automorphism orders are divisible by three, by strong Torelli: for a nonhyperelliptic curve the polarized group is the product of its curve automorphism group and {±1}.

## 2. A finite list of elliptic covers from the genus-two quotients

Any genus-two quotient in the pure type has 140 points over F101 and 9884 over F101², as given by the Frobenius traces −19 and (−19)²−2·101 on E. Its six hyperelliptic branch points fall in two irreducible cubic orbits from section 1. Neither contains infinity. PGL2(F101) is transitive on irreducible cubic orbits: an ordered Frobenius orbit maps to another by the unique homography of their triples, which Frobenius fixes. Set the first cubic to x³+x+1 and enumerate the other monic irreducible cubic. The quadratic twist having 140 points is determined by the sign of the character sum including infinity. This enumeration is allowed to repeat isomorphism classes.

[genus2.cpp](genus2.cpp) and [independent.mjs](independent.mjs) use different enumeration methods and agree on nine models. [genus2_check.py](genus2_check.py) directly checks that all nine have 9884 points over the quadratic extension. For an elliptic quotient of one of these genus-two curves, its involution descends to a nonidentity homography of the hyperelliptic base. [genus2_pgl.py](genus2_pgl.py) finds every such homography by sending a designated cubic root to each of the six roots, which determines the other two images by Frobenius. It tests preservation of the six roots and computes both candidate lifts by polynomial substitution. Only three of the nine models possess a nonidentity reduced rational involution. Both lifts of each have two rational fixed points.

To compute the difference of the two branch points on the elliptic quotient, send the two fixed base coordinates to 0 and infinity. The sextic in the new x coordinate is even, and each quotient has a cubic model using x² or x⁻² (with y or y/x³, respectively). The branch points are opposite points with cubic x coordinate 0. [triangle.py](triangle.py) changes the two cubic models to the fixed E model and doubles these points on E. Accounting for both signs and both isomorphisms to E, the nonzero branch differences lie in

    Delta = { (44,25), (44,76), (56,13), (56,88) }.

Changing the origin of the elliptic quotient translates both branch points and leaves their difference unchanged.

## 3. No rational Klein four group

Every nontrivial involution has quotient genus 1 or 2 by Riemann–Hurwitz and the pure isogeny condition. A genus-zero quotient of an involution would be the hyperelliptic map. For three involutions of a Klein four group, character decomposition on first cohomology gives sum of their quotient genera equal to 4 plus twice the full quotient genus. Thus the only possibilities are (1,1,2) and (2,2,2).

* **(1,1,2):** The full quotient has genus zero and a rational point, so it is a projective line. The two elliptic quotients are double covers with four branch points each, meeting in one branch point: the full degree-four cover has seven geometric branch points by Riemann–Hurwitz. The common point is rational; send it to infinity and translate its elliptic ramification points to the origins of their respective E models. The two cubics must then be f(x) and f(ax+b) for f=x³+x+35, a≠0. They have no common finite root unless equal up to scale, which coefficient comparison shows occurs only at (a,b)=(1,0). The normalized fiber product has at most 174 points among the other 10,099 cases. The affine part is the direct count of pairs of square roots; infinity contributes 1+chi(a³). Two implementations agree.
* **(2,2,2):** The full quotient has genus one, hence is E after choosing an origin. The degree-four cover has three geometric branch points. For each of its three involutions, Riemann–Hurwitz says it fixes exactly two geometric points upstairs, so precisely one base branch point has that inertia group. Because all automorphisms are rational, each of the three branch points is rational. The three intermediate genus-two double covers use the three pairs of branch points. Thus all three pair differences must lie in Delta. Direct addition on E finds no P,Q in Delta with P+Q in Delta; this rules out a triangle of such differences.

## 4. No rational cyclic group of order four

Let g be the full quotient genus, r the number of geometric full-inertia branch points and s the number of index-two branch points. Then 6=4(2g−2)+3r+2s. The unique involution fixes r+2s points upstairs.

* **Involution quotient genus two:** r+2s=2, so g=1,r=2,s=0. The two branch points on E have difference in Delta. For each P in Delta translate the pair to (P,O). Since #E(F101)=121, a Miller function has divisor 121(P−O), and 121 is odd. The cyclic degree-four covers of E with precisely this branch pair and these ramification indices are therefore represented by fourth roots of this function or its inverse, times field constants. Indeed the Kummer exponents at the two points are 1 and 3 because their sum is zero modulo four; replacing by an inverse gives the same models up to constants. After matching valuations modulo four, the only additional possibility would be a rational 4-torsion divisor class on E, but #E(F101) is odd. [cyclic4.py](cyclic4.py) evaluates the function with both repeated-addition and binary addition chains, using the leading local term when numerator and denominator vanish. Over all constants the largest rational point count is 166.
* **Involution quotient genus one:** r+2s=6, so either g=1,r=0,s=3 or g=0,r=4,s=1. In the first case the intermediate elliptic double cover is étale, impossible because the upper elliptic curve would have a rational nonzero 2-torsion point from the deck translation. In the second case the intermediate double cover is E→P¹. Its four branch points consist of rational infinity and the irreducible cubic f; choose the infinity ramification point to be the elliptic origin. There is one further rational index-two branch value a. Kummer exponents at all three roots of f agree, and by inverting the generator they may be made 1. The exponent at a is 2 and infinity then has exponent 3. Since P¹ has no divisor-class ambiguity, the models are z⁴=d f(x)(x−a)². To give E of trace −19, d must be a square. The count is by quartic residues away from a, by the square-root count of d f(a) at a on the normalization, and by one point at infinity. The largest count is 159.

## 5. Effect on the lattice list

The two sections above rule out every subgroup of order four, because those groups are precisely the cyclic group and the Klein group. The [Schiemann catalogue for discriminant −43](https://www.math.uni-sb.de/ag/schulze/Hermitian-lattices/D-43/dim4) lists 69 unimodular positive-definite rank-four Hermitian lattices. The [catalogue explanation and classification reference](https://www.math.uni-sb.de/ag/schulze/Hermitian-lattices/README.html) describe completeness within a genus; the rank, definite signature, class number one and odd fundamental discriminant give one unimodular genus here (see [Jürgens and Zimmermann](https://arxiv.org/abs/1512.03297)). For comparison, the listed reciprocal automorphism orders sum to 15355/1152. Principal polarizations correspond to these forms under the ordinary module equivalence and the product principal polarization on E^4.

Eight forms have a norm-one vector, and hence split a principal elliptic factor, impossible for a smooth curve's Jacobian. Among the rest, 12 have group order divisible by three and 12 have 2-power group order at least eight. All 12 in that last category would have rational curve group of 2-power order divisible by four under Torelli, hence a subgroup of order four. The six forms of polarized group order two and 31 of order four remain. This does not assert that any of those forms are Jacobians.

## Replay

Run in this directory, with Python 3, a C++ compiler, and Node.js.

```sh
g++ -O3 -std=c++17 genus2.cpp -o /tmp/g2-replay
g++ -O3 -std=c++17 roots.cpp -o /tmp/g2-roots
/tmp/g2-replay > genus2.out
sed -n 's/^candidate //p' genus2.out | /tmp/g2-roots > roots.out
python3 genus2_check.py
python3 genus2_pgl.py
python3 triangle.py
python3 cyclic4.py
python3 fiber19.py
node independent.mjs
curl -fLsS https://www.math.uni-sb.de/ag/schulze/Hermitian-lattices/D-43/dim4 -o /tmp/d43-dim4-replay
sha256sum /tmp/d43-dim4-replay
python3 catalogue.py /tmp/d43-dim4-replay
```

The catalogue file used here has SHA-256 `1f3428cec1776bd6eefbba758350f0fa96eb12577f2ccb1e7aeafa9f2a108dd0`. No external peer review has been completed.

Follow-up: [exact genus-two double-cover enumeration and further lattice exclusions](double-cover/README.md). Nineteen polarization classes remain.
