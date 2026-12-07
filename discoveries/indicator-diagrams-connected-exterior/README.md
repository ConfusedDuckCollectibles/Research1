# Prescribed indicator diagrams: an exact criterion when exterior overlaps are connected

This proves a necessary and sufficient test for the connected-exterior case of [Eremenko's Problem 2, *Indicators of linear combinations* (July 2026)](https://www.math.purdue.edu/~eremenko/dvi/indi2.pdf). In particular it covers any number of prescribed compact convex diagrams sharing a point, in any dimension of the coefficient space. It gives a finite rank test and explicit rational germs for polygonal inputs in a finite family. Exterior unions with holes are not covered by the necessity argument. This does not settle the arbitrary-order indicator or regular-growth questions.

## Statement

Let A be any set of nonzero row vectors in Cⁿ, and assign to each a ∈ A a nonempty compact convex set Kₐ in the complex plane. A germ at infinity is normalized to vanish there. A compact convex *carrier* of a germ is a compact convex set outside which the germ has a single-valued holomorphic extension, including infinity. We seek n germs F, written as a column, for which each aF has Kₐ as its smallest compact convex carrier.

For p in the plane set
```
W(p) = span_C { b ∈ A : p ∉ K_b },
L_a = { p : a ∉ W(p) }.
```
The criterion is **Kₐ = conv(Lₐ) for every a** (the convex hull of the empty set is empty).

* The criterion is **sufficient without any connectedness hypothesis**.
* It is **necessary** if the complement in the sphere of the union of any at most 2n of the assigned compacts is connected. A common point of all the Kₐ implies this: each such union is star-shaped, and each point outside it can travel radially away from the common point to infinity.

## Necessity: glue continuations on exterior overlaps

Write U_b for the complement of K_b in the sphere. Whenever a is in the span of a finite B contained in A, with at most n independent rows, write a = Σ λ_b b. The function Σ λ_b (bF) is holomorphic on U_B = ∩_{b∈B} U_b, with the normalized germ aF at infinity. Use also B={a}, so the original exterior is included.

Two such functions agree near infinity, and their overlap is U_{B∪C}, the complement of at most 2n compacts. It is connected, so the identity theorem gives agreement on the entire overlap. Taking all representations therefore defines a single-valued extension on the union of the U_B. A finite set of at most n rows witnesses every span membership; consequently this union is exactly the sphere minus Lₐ.

Indeed Lₐ is closed (failure of membership in Lₐ is witnessed by finitely many open exclusions) and contained in Kₐ (a itself witnesses exclusion outside Kₐ). Thus it is compact. If Lₐ is empty, the extended function is identically zero and has no smallest nonempty compact convex carrier. Otherwise conv(Lₐ) is a compact convex carrier. Minimality of Kₐ gives Kₐ ⊆ conv(Lₐ), and the reverse inclusion follows from convexity.

## Sufficiency: choose poles that vanish in the right linear combinations

Assume the criterion holds. First, every Lₐ is contained in the union of the compacts of a fixed finite row basis from A, since outside that union all the basis rows are in W(p). Hence all Kₐ lie in the common bounded convex hull of those basis compacts.

There are at most countably many distinct Kₐ, even when A is uncountable. For a direction u from a countable dense subset of unit directions, let hₐ(u)=max_{p∈Kₐ} Re(conj(u)p). For rational t define V(u,t) as the span of rows b with h_b(u)≤t. We have a ∈ V(u,t) exactly when hₐ(u)≤t: in the nontrivial direction, every p with Re(conj(u)p)>t is outside the compacts of all generating rows, hence is not in Lₐ when a ∈ V(u,t). Apply the criterion to get the claimed implication. The membership profile of a in this countable collection of subspaces determines the support function on the dense subset and thus Kₐ. The profile itself is determined by the intersection of the listed subspaces containing a (use Cⁿ if none). In finite dimension this intersection is attained by a finite subcollection, by taking a finite intersection of smallest dimension. There are only countably many such finite subcollections.

For each distinct Kₐ, choose a countable subset of its extreme points whose closed convex hull is the whole compact. This is possible by planar convexity and separability; it includes the endpoints in the segment case and the point in the singleton case. Every extreme point of conv(Lₐ) lies in Lₐ, by expressing it as a finite convex combination of points of the compact Lₐ and using extremality. Enumerate the union of the chosen points without repetition as p₁,p₂,…

At p_j let v_{j1},…,v_{j d_j} be a unit-norm basis of the annihilator of W(p_j) in the column space. Use the complex bilinear row-column pairing. For a positive coefficient c_j define
```
F(z) = Σ_j c_j Σ_{k=1}^{d_j} v_{jk}/(z-p_j)^k,
c_j = 2^(−j) min(1, min_{i<j}|p_j-p_i|^n),
```
where the empty inner minimum is ignored. All terms that survive after projection by a have p_j ∈ Kₐ. The series converges normally outside a large disk and vanishes at infinity. After projection by a it converges normally on the sphere minus Kₐ: away from the compact each denominator is bounded from zero, the orders are at most n, and Σ c_j converges. So Kₐ is a carrier.

To prove minimality, take a selected p_m for Kₐ and a supporting outward unit normal u there. Along z=p_m+εu with ε>0, every other surviving center p_j belongs to Kₐ and |z-p_j|≥|p_m-p_j|. Contributions from earlier centers are bounded since there are finitely many. For each later j and every k≤n, c_j/|p_m-p_j|^k≤2^(−j), so the entire latter sum remains bounded. At p_m, since a∉W(p_m), at least one a v_{mk} is nonzero, and the highest surviving order makes the projection unbounded along the same ray. If another compact convex carrier omitted p_m, the two extensions would agree outside their union by the identity theorem. In fact, the complement of the union of two planar convex compacts is connected: if they intersect their union is star-shaped; if disjoint, a separating line and paths avoiding each individual compact give connectivity. Thus an alternative carrier cannot omit p_m. Since the selected points convexly generate Kₐ, any compact convex carrier contains Kₐ.

## Finite polygonal test

For finitely many polygons (including segments and points), the criterion is equivalent to a ∉ W(p) at every vertex p of Kₐ. In the positive case the pole series then needs only those finitely many vertices. With rational coordinates and real rational row coefficients, membership and ranks can all be computed exactly. The additive Borel transform correspondence sends each term 1/(w−p)^k to z^(k−1) exp(pz)/(k−1)!, giving finite exponential-polynomial witnesses on the entire-function side where the order-one convention applies.

Run `python3 check.py` with no third-party dependencies. It verifies a six-row example satisfying Eremenko's directional maximum condition but impossible by the vertex test, and verifies a feasible example by comparing the test with actual rational pole coefficients. The negative example has five proper diagrams and a common point. It illustrates why agreement of outer directional maxima need not control an inner exposed vertex. The paper's general failure of that maximum condition for n≥3 is not new; the result here is the exact realizability criterion under the stated geometric hypothesis.
