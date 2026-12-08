# The maximum for genus four over F₆₁ is 118

**Computer-assisted result, not externally peer reviewed.** The [published range](https://manypoints.org/Details.aspx?g=4&q=61) was 118–119. Everett Howe supplied a curve with 118 points. This proof excludes 119.

[The earlier reduction and its exact replays](../../discoveries/genus4-f61-stable-reduction/) deal with every case except the stable-bundle branch of cubic covers. This directory closes that branch. A possible 119-point curve necessarily covers one of three elliptic curves. Each remaining family has a six-dimensional space of section coefficients, and none of the projective cubics has 119 rational points.

## Why the stable search is exhaustive

Use the degree-3 triple-cover presentation of [Miranda and Casnati–Ekedahl](https://www.math.colostate.edu/~miranda/preprints/TripleCoversInAG.pdf): on a given elliptic base E, the space of admissible cubic data is contained in the sections of Sym³(T)⊗det(T)⁻¹ with T the rank-two, degree-three Tschirnhausen bundle. Relative degree three gives a zero-dimensional cubic on every projective-line fiber. It is enough to count all candidate sections, without imposing geometric smoothness, because this search finds zero hits.

For each remaining E, its group has order 74. Use the dual 2-isogeny π:E′→E arising from the rational point of order 2, and set T=π_* O(3O). It has rank 2 and degree 3 by Riemann–Roch on genus one. If it had a subline of degree at least 2 after algebraic closure, pullback would give a nonzero map from a line bundle of degree at least 4 into a sum of degree-three line bundles, which is impossible. Thus it is geometrically stable. By [Atiyah's indecomposable bundle classification](https://math.berkeley.edu/~nadler/atiyah.classification.pdf), stable bundles of coprime rank 2 and degree 3 are classified by determinant. Each determinant class is covered by translating the base: translation changes the determinant class by three times a point, and 3 is invertible in the group of order 74. A fixed geometric isomorphism class of these stable bundles has only one rational form: its geometric automorphism group is the multiplicative group, and Hilbert 90 makes the descent twist trivial.

Write E′ in the form y²=x(x²+a x+b) with the nonzero point in the kernel Q=(0,0). From the three base models y²=x³+Ax+B in the reduction, shifting their rational 2-torsion to x=0 and applying the 2-isogeny gives (a,b)=(0,53),(54,50),(36,51). The deck involution σ is translation by Q and sends (x,y) to (b/x,−by/x²). Pullback splits T into O(3O) and O(3Q), swapped by σ. The determinant twist gives a minus sign under that swap. Thus a descended section is exactly
```
f X³ + g X²Y − (g∘σ) XY² − (f∘σ) Y³
f = c₀ x² + c₁ x³ + c₂ xy
g = g₀ + g₁ x + g₂ y .
```
Indeed f belongs to H⁰(6O−3Q), whose displayed basis has the required pole and vanishing orders (use div(x)=2Q−2O) and is independent; g is the usual basis of H⁰(3O). These spaces each have dimension 3 by Riemann–Roch; the other two monomial coefficients are determined by descent.

## Rational fiber check

Above a rational base point we choose one lift P on E′. At a split fiber both lifts are F₆₁-rational; the displayed form gives an ordinary cubic in projective coordinates. At an inert fiber P is defined over F₆₁² with P^61=σP. Descent interchanges X,Y under Frobenius. Write X=S+√2 T and Y=S−√2 T, with S,T in F₆₁ and (S,T) nonzero up to common scaling. Substitution and division by √2 yields a cubic over F₆₁ whose projective roots count the rational points. Here 2 is a nonsquare. The exceptional lift O (paired with Q) uses t=−x/y and local generators t⁻³ and 1 of the two pulled-back line bundles. The corresponding finite cubic in X,Y has coefficients (c₁,−g₂,−g₀,−b²c₂); this follows from x~t⁻², y~−t⁻³ and the displayed translation. These cases give exactly 74 rational base fibers per curve.

`stable_data.py` builds the linear maps from the six section coefficients to the four coefficients on each fiber. `stable_direct.py` independently counts the projective roots of those descended forms over the quadratic field for every nonexceptional fiber, testing the six section basis vectors and eight deterministic mixed vectors on each base. `stable_short.cpp` uses an exact lookup table for projective cubic roots over F₆₁ and modular addition in four packed byte lanes. A zero cubic on a rational fiber is impossible for a finite cover and is assigned a score of 255 so cannot create a hit at 119. All other local scores are 0 through 3.

Normalize by the first nonzero coefficient. The scanner also uses negation on E′ (y→−y), which descends to the base, flipping c₂ and g₂ and preserving point counts. If c₀ or c₁ is nonzero, keep a representative with c₂≤30. When c₂=0 and there is a nonzero even coefficient, keep g₂≤30. The charts with only odd coefficients, or with c₂ itself as the normalizing coefficient, are retained as written; the pruning may retain duplicates but never removes the last representative of an orbit. The exact scan checks **429,565,326 vectors per base** and zero have 119 points. `stable_scan.cpp` is the version without the inversion pruning; its full run on the first base agrees, testing 858,672,906 projective vectors.

## Replay

```sh
python stable_direct.py
c++ -O3 -march=native -fopenmp stable_short.cpp -o stable
for i in 0 1 2; do OMP_NUM_THREADS=8 ./stable "$i"; done
```

Expected tested counts and zero hits are in `stable-results.txt`. The computational result is restricted to this single finite-field question.
