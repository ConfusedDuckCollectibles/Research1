# Neither-rich size 68: mixed 11-point and 10-point planes are impossible

Technical note, 28 November 2026. Let (E,A) be a hypothetical spectral pair of cardinality 68 in F17³, with affine plane cap eleven on both sides. If E has an actual eleven-point affine plane, A has no ten-point or eleven-point affine plane. The case of two eleven-point planes was separately eliminated in NEITHER-RICH-BOTH11. This note rules out an eleven-plane opposite an actual ten-plane. Its result is not an exclusion of isolated high normals or of cardinality 68 as a whole.

## 1. Exact oriented atlas and proof strategy

In the notation of NEITHER-RICH-CYCLE-TOMOGRAPHY no high normal in one mate is orthogonal to a high normal of the other. Thus a chosen actual 11-plane of E and actual 10-plane of A have nonorthogonal normals, and each mate is an injective height graph over its quotient of high type Q14 or Q15. The nonorthogonal adapted splitting identifies each of the two actual selected affine plane pieces with an actual subset of its own Q. The two quotients couple through the exact dual-matrix criteria in NEITHER-RICH-ISOLATED-COPIES, not just through independent direction shapes.

Reuse the proved generator of actual affine copies and scan all 4,896 projective two-by-two dual matrices. This specialized replay retains only oriented pairs with left size eleven and right size ten. It sees exactly 5,008 matrix-labelled pairs of two actual site subsets; 3,544 distinct oriented site-subset pairs after dropping repeated matrix labels. Under independent verified linear stabilizers of the two Q fixtures, the respective orbit counts are:

    side                           Q14         Q15          total
    eleven-plane (raw copies)       48           8             56
    eleven-plane (orbits)           12           1             13
    ten-plane (raw copies)          78         328            406
    ten-plane (orbits)              21          45             66

The exact compatibility graph on these orbit classes has 124 oriented edges. Its names and exact multiplicities are in the atlas output. Every edge will be ruled out using the same implication: the *eleven-site marked shape* forces order-nine moments on the opposite mate, and the *ten-site marked shape* makes those moments impossible on that mate. No inference about degrees of the actual arbitrary height functions is needed.

## 2. Every actual eleven-site orbit forces order-nine moments on its mate

Translate the selected eleven-plane of E to vertical height zero. Let P be the eleven marked sites in its exact Q fixture, and R=Q minus P. All h_r for r∈R are nonzero. Every M_j(v)=Σ_{a∈A}⟨v,a⟩^j is zero on genuine E differences for 1≤j≤9, by uniformity. Both Q fixture jets horizontally through nine vanish (directly checked in NEITHER-RICH-BOTH11); the horizontal part of M_j is therefore the zero polynomial regardless of the invertible horizontal pairing. Divide M_j by the vertical coordinate and set that coordinate to 1. If M_j were nonzero, this produces a nonzero bivariate polynomial f of degree≤8, whose evaluation is zero at the directions

    (r−p)/h_r                     for every p∈P,
    (r−s)/(h_r−h_s)              when h_r≠h_s,

with any actual r,s∈R. Equal heights give horizontal differences and impose no extra condition on f. These are simultaneous exact E difference constraints after the actual nonorthogonal splitting. Heights use the signed values in F17, not ratios identified up to sign. Normalize the first chosen outside height to one by a nonzero vertical change of scale; it preserves existence of any such f.

Four of the thirteen orbits have already been treated in NEITHER-RICH-BOTH11. The mixed-branch checker explicitly verifies a Q-stabilizer map to each old marked representative. The old patch and signed-domain proof uses only the actual Q and its marked 11-site subset, not the size of the opposite zero slice, so the conclusion transfers unchanged.

For the other nine orbits, choose the same short ordered schedule of actual outside sites, namely complement indices (0,6,12,18,24,30,36,42,48,54) in the saved lexicographic Q order. On each DFS prefix try every allowed nonzero height for the newly anchored r and add the eleven rank rows from differences to P. **At that same prefix add its actual signed difference to each previously anchored outside site with different assigned height.** Compute exact row-echelon rank on the 45 degree≤8 coefficients, discarding only at full rank. The whole height-space tree beneath a full-rank prefix is impossible. This earlier use of real pair differences drops every one of the nine cases by depth 6, 7 or 8; no rescue by untried heights at the other sites is possible. Verified counts:

    Q14 orbit index    rank prefixes    first depth with no live prefix
     0        16609       6
     1        17601       6
     2        18113       6
     3        17697       6
     4        17633       6
     5        15937       6
     9        15873       7
    10        24577       7
    11        23841       8

Exactly 167,881 prefixes overall. No cutoff hit and no surviving nonzero kernel. The PATCH executable emits the exact inherited maps and per-depth rank traces. Thus each actual eleven-side orbit forces all mixed A moments through degree nine by exact polynomial polarization in characteristic seventeen.

## 3. Every compatible ten-site height is incompatible with those moments

In the actual ten-plane chart of A, its projected ten-site set P has height zero and every one of the 58 other actual sites has nonzero height. The 45 linear M≤9 equations at height power one and planar weight degree≤8 have rank exactly 45 in every one of the 66 possible ground-shape orbits. Let L_u(t) be its height at outside site u as a linear function in the 13 free variables t. The j=2 and j=3 moment equations have 36 quadratic rows and 28 cubic rows respectively. Multiply each quadratic by every free variable and append all cubics. This is a span of degree-three consequences which every actual height solution must obey.

In the 455-dimensional space of cubic monomials, the first exact verifier obtains
  - 59 orbit kernels of rank 454, each with all 58 individual polynomials L_u³ in its row span;
  - two of rank 451, again with all 58 cubes in the span;
  - five of rank 432, with no individual cube in the span.

The first 61 cases immediately force zero outside heights and contradict the actual plane. Rank alone is not the certificate; membership of the powers is explicitly checked.

For each of the last five, the second verifier independently builds the same cubic consequence space and computes a compact degree-four consequence quotient. Order cubic and quartic monomials by the exact additive base-eight index (all exponents here at most four, so no carries). For a quartic monomial divisible by a leading cubic pivot, select one corresponding variable multiple of the cubic relation and rewrite that monomial as a linear combination of higher indexed monomials. This is an exact consequence. Recursive descending reduction yields a normal form in those quartic monomials not divisible by any cubic pivot. There are exactly 23 of these in every case. Reduce every variable multiple of the cubic pivot rows and every genuine quartic height-moment row (weight degree≤5) to that same 23-dimensional space. Their exact residual span has rank 23 in all five cases. Reduce each L_u⁴ and check it belongs to that span. Thus every one of the 58 fourth powers is forced to zero in every residual case. The rewrites only subtract genuine necessary equations, and passing to the span of the remaining independent monomials does not assume a Gröbner basis. Equivalently, the rewrite quotient plus residual span accounts for the full 1,820-dimensional degree-four span. Either route contradicts all outside heights being nonzero.

Hence every actual edge of the mixed atlas is impossible. Combining with NEITHER-RICH-BOTH11, a neither-rich pair with an actual 11-plane on one side has opposite plane cap at most nine. In particular the simultaneous-high regime not yet closed has maximum physical plane size ten on both sides. Cases with exactly one high mate and both-cap-nine remain separate.

## 4. Replay

Save the four source files by omitting their trailing storage .md and run Node. ATLAS reconstructs the exact oriented origin sets and compatibility edges (~23 s), PATCH covers the thirteen left orbits using inherited certificates and new signed-rank trees (~30 s), CUBIC covers all 66 right orbits (~67 s in V8), and QUARTIC resolves the five cubic residual orbits (~14 s). Each result must match its frozen EXPECTED file. All fixtures are explicit and all arithmetic is exact F17. No cutoff, floating ranks, direction-only extrapolation, publication, or priority claim.
