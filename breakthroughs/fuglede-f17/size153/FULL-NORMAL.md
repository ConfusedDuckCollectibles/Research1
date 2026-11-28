# F17 cubed, size 153: no completely layered member; restrictions at every full-plane normal

Private technical checkpoint. Original derivation and exact finite replay. Scope: for a hypothetical spectral pair of two 153-point sets in dual three-dimensional vector spaces over F17, neither set can be a disjoint union of nine parallel 17-point plane sections. More strongly, any affine plane normal with a 17-point section must have f full and e empty parallel sections with 1≤f and f+e≤6. Thus its class contains at least 11+f nonempty sections. This does not exclude all size-153 pairs; in particular the both-no-full-plane route is untouched by the final argument here.

## 1. Primary inputs and elementary bounds

Let E⊂V, A⊂V* be a spectral pair, and use the canonical evaluation pairing. For a finite set P, D(P) is its projective direction set of nonzero differences, and U(P) is the set of projective functionals with equidistributed dot products on P. The spectral identity in both directions and the prime cyclotomic relation give D(A)⊆U(E) and D(E)⊆U(A). Cardinalities on every uniform plane are 9.

Every affine plane section of E or A has at most 17 points, and every affine line has at most 8 points. For the first claim, if an affine plane contained more than 17 points, it would determine all 18 directions of its affine plane. Its dual partner would then be uniform in a full pencil of 18 directions. For a pencil of all normals annihilating a fixed line direction, the sum of the 18 plane occupancies through any parallel affine line of size a is 153+17a, impossible to equal 18·9. To see the second claim, every such pencil has at least one uniform normal: the partner has 153>17 points, so two have the same value on the line direction and their difference is a nonzero normal in the pencil. The resulting sum bound is 153+17a≤9+17·17, hence a≤8.

**Full graph finite gate.** Any 17-point plane section with line cap 8 determines at least 14 directions. Otherwise choose 5 absent projective directions, normalize three to vertical, horizontal, and slope 1 by PGL(2,17), and enumerate all normalized palettes up to the changes of the chosen ordered triple; there are four representatives. Vertical missing makes the set a complete graph, and translate height to f(0)=0. The verifier visits 17,821, 16,139, 15,543, 14,873 MRV nodes and finds no graph. This is a cap-8 variant of the [previous size-170 graph code](https://github.com/ConfusedDuckCollectibles/Research1/blob/41c9dd1d4aa3c47921ad6a1179548d524f410f3f/discoveries/fuglede-f17-170/verify-170-atlas.cjs). A separate point-exact-cover implementation gave corresponding zero results. The [prime Fourier support inequality](https://arxiv.org/abs/math/0308286) will also be used: the finite Fourier transform of a complex nonzero vector supported on h points of F17 has at most h−1 zeros.

## 2. Shadow at the normal of any full plane

Suppose E has a 17-point section at normal α∈V*. That normal is nonuniform on E, so α∉D(A), and the quotient A→V*/⟨α⟩ is injective. Let Q denote the resulting 153-point Boolean planar set. The full E plane's at least 14 determined directions are normals to uniform parallel line classes on Q; hence there are at most four exceptional classes (an exceptional class is a direction of lines whose occupancies are not all 9). More precisely, the direction u∈ker α in which E has a within-plane difference corresponds to line direction d in the quotient with d·u=0.

For completeness, use the integer Radon reconstruction: if L is the number of exceptions and g_i their projection profiles in coordinates ℓ_i, then

    sum_i g_i(ℓ_i(x,y)) = 9(L−1)+17·1_Q(x,y).

This follows by summing all 18 occupancies through the point, counting it 18 times if present and every other point once. Write each g_i modulo 17 as a reduced polynomial in its single argument. Their degrees are at most max(0,L−2) when L is nonzero: in any degree j≥L−1 with j≤16, the powers ℓ_i^j are linearly independent. Indeed, after picking a coordinate avoiding all those L projective directions, the first L coefficient comparisons give a Vandermonde on the distinct slopes, with nonzero binomial factors modulo 17. A constant residue profile with mean9 must be uniform unless its residue is 0; an exceptional zero-residue profile has occupancies all 0 or 17 and gives a union of nine complete parallel lines, whose other profiles are uniform. The all-uniform case would imply the non-Boolean constant 9/17 by the same Radon identity. Thus L≤2 gives nine complete parallel lines.

For exactly three exceptions all profiles are affine nonconstant; each integer profile of mass153 takes the values 1,…,17 exactly once (lift its sole zero residue to 17). Normalize their first two values to the coordinates x,y by a common invertible affine change. The Radon identity modulo 17 then gives the third affine profile 1−x−y. With F(z) the representative in 1,…,17, the Boolean set is exactly
    Q_tri={(x,y):F(x)+F(y)+F(1−x−y)=35}.
This is the familiar triangular three-exception configuration; compare [Kiss–Somlai, Special directions on the finite affine plane](https://doi.org/10.1007/s10623-024-01404-y). No novelty claimed for its classification.

For exactly four exceptions, [Wang, Proposition 6.4 and Table 3, row 27](https://arxiv.org/html/2609.20495v2#S7) gives a single affine type at this cardinality, the complement of his 136-point set. Use the square-class-equivalent representative from Proposition 6.4:
    Q_W={(x,y):[−2x²+6]+[y²+6]+[−2(y−x)²+6]+[(y−2x)²+6]=24},
where [] is the least residue. The corresponding sum takes only 24 and 41; the 24 level is the complement, of size 153. The verifier checks the cardinalities and the line counts of both written representatives.

## 3. Common palette test for the two exceptional shadows

Choose a linear splitting V*=V_0⊕⟨α⟩, regard the planar quotient as V_0, and denote by E_s each affine section at α(e)=s. For a fixed projective direction d in V_0, choose a nonzero representative and define

    H_d(s) = sum_{e in E_s} ζ^(d·e),
    Ω_d = {w∈F17 : (d,wα) is the direction of a difference of A}.

More precisely the latter writes an A difference as a nonzero multiple of d+wα in the chosen splitting. By spectral orthogonality, the Fourier transform of H_d vanishes on Ω_d. If H_d is not identically zero, call the chart d active. If the E normal occupies h nonempty planes, H_d has at most h nonzero entries, whence |Ω_d|≤h−1 by the prime Fourier support inequality.

Every regular line of Q parallel to d has exactly 9 points. Using an affine abscissa x on that line and lifting in the α direction gives a planar graph with its specified 9-point abscissa set, line cap 8, and finite slopes contained in Ω_d. Crucially the palette is common to all 17 parallel 9-point graphs at this d. Negative obstruction therefore uses intersection of possible palettes, not only individual grid existence.

The verifier enumerates every such cap-8 graph for a 9-point domain and a padded allowed palette of size k, k=8,9; k=10 is a stress control. Domain transformations t→at+b, heights y→ay preserve every slope, and palette transformations y→cy+dt preserve every domain, with a,c≠0. Quotient by AGL(1,17) separately for abscissae and forbidden finite slopes. Translate the first height to zero. Exact DFS assigns a height at a time, deleting from each other point's domain the values making any forbidden slope; a partial count of 8 on an allowed line prevents adding a ninth on that line. The true line cap and slopes of every reported k=8 graph are rechecked by counting pair multiplicities per affine line. There are 24,310 possible abscissa masks in 95 orbits.

* k=8: 95 palette orbits, 620,695 DFS nodes, 135 nonempty cells on 23 domain orbits, 286 normalized graphs. Every regular slope of Q_W or Q_tri has some 9-point line whose domain is impossible even for an individually chosen eight-slope palette.
* k=9: 95 palette orbits, 967,359 nodes, 1,957 nonempty cells, 4,227 graphs. Eight of the 14 regular directions of Q_W and 12 of the 15 regular directions of Q_tri have **no common palette** for their 17 parallel nine-point graphs.
* Optional k=10 control: 75 palette orbits, 1,884,026 nodes, 6,807 nonempty cells, 60,201 graphs. Every regular direction of both shadows now has a common palette in this relaxation; no further bound follows from separate graphs.

A fixed full E section has at least 14 determined directions. In each corresponding d (regular for Q), that section's Fourier coefficient H_d(s) is nonzero: in a 17-point plane set, absence of d-normal equidistribution is equivalent to two points having equal d coordinate, i.e. determining the corresponding dual direction. Thus all 14 regular d are active for Q_W and at least 14 of 15 for Q_tri. The k=8 gate already excludes these shadow cases when h=9. The k=9 gate forces at least ten actual slopes in each of the eight indicated Wang charts and at least eleven of the twelve indicated triangle charts active. Thus h≥11. Section 5 sharpens this.

## 4. Excluding perpendicular nine-full-layer pairs

If E consists of nine complete full planes and A has the union-of-lines quotient from §2, then A has nine full planes with normal e∈ker α (each full parallel line of Q lifts to 17 points). The layer normals e and α are perpendicular in the dual pairing, so both projections are injective along the other member's layer normal. In dual bases one may write

    E={(x,f_s(x),s):x∈F17,s∈S},   A={(u,t,g_t(u)):u∈F17,t∈T},

with |S|=|T|=9. Each section is a complete graph because of this second injectivity. For r∈F17 use the chart with differences d proportional to (r,1,w) in V*. At least 14 choices of r are active, by applying the 14-direction gate to any E section (one direction, vertical, is missing, and the r labels parametrize all remaining directions). For each of them the set of slopes w has size at most 8. For every x∈F17 the vector (g_t(x+rt)) over t∈T is a realized chart graph (a slice u−rt=x) and hence its t domain and common allowed palette occur in the k=8 atlas of §3.

Normalize T once, using t→at+b. All further palette normalizations act y→cy+dt on every graph in each fixed chart, followed by normalizing the first height to zero. For a fixed normalized T, form W_T⊂F17^9 by taking the span of the all-one vector and all **within-cell** height vector differences over every viable palette for that T. At a given active r all x use one normalization and one padded palette; subtracting the x=0 vector cancels the chart's t-shear, and undoing a first-height translation adds an all-one vector. Thus all positive-x polynomial coefficient vectors of (g_t(x+rt)) belong to W_T. This follows by interpolating in the x variable and using the closure of W_T under linear combinations.

Let c∈W_T^perp have nonzero entries on k≤4 coordinates, with d the maximum degree of their reduced g_t polynomials. If d≥k, then for j=0,…,k−1, the coefficient of x^(d−j) in ∑_t c_t g_t(x+rt) is a polynomial in r of degree at most j vanishing at ≥14 distinct active r. It therefore vanishes identically. Its top r^j coefficient is binom(d,j)∑_t c_t a_t t^j, where a_t is the degree-d coefficient of g_t. The binomial factors are nonzero (d≤16). Invert the Vandermonde on the k distinct labels in the support of c, obtaining c_t a_t=0 for every such coordinate, contradicting the definition of d. Therefore all g_t on the relation support have degree at most k−1, not k−2.

The atlas finds such a relation through each of the first two coordinates for every one of the 23 viable T (they need not be the same relation); this is checked exactly by showing the specified column is dependent on the other columns in a support of size at most four. For these same two coordinates the height difference takes at most eight values in each cell (normalization preserves the alphabet size). Therefore g_t and g_t' have degrees at most three, and for every active r the reduced polynomial g_t(x+rt)−g_t'(x+rt') has image size at most eight. Every nonconstant polynomial of degree ≤3 has image size at least nine: linear is bijective, quadratic has nine outputs, and cubic, after field translation and nonzero height scaling, is x³+bx plus a constant. Direct 17-case replay gives sizes 17 for b=0 and 11 for all b≠0. Thus the displayed difference is constant in x for all active r. Use two distinct r to eliminate g_t: g_t' has constant discrete derivative at a nonzero displacement (r−r')(t'−t). Since the field is prime, iterating this displacement forces g_t' affine. Its graph would be a 17-point line, contrary to cap 8. This excludes the parallel-union quotient when E was completely layered. Together with §3, neither pair member can be completely layered. In particular for an arbitrary E full-plane normal the union-of-lines A-shadow is now also excluded, since it would make A completely layered.

## 5. Extra restrictions at every full-plane normal

In either residual shadow for a full E plane, an active d with ≥10 actual slopes w gives, over F17, for each 0≤k≤9, a polynomial identity

    sum_(e in E) (d·e + w α(e))^k = 0   as a polynomial in w.

For every w∈Ω_d the direction is uniform on E, and summing any degree ≤9 over F17 with multiplicity 9 is zero; hence the polynomial has ≥10 zeros and degree ≤9. Its top coefficient is ∑_s s^k |E_s|. If the reduced mod-17 population polynomial was ∑_{j=0}^{16} b_j s^j, these identities kill b_16,…,b_7, since the only positive multiple of 16 among possible j+k is 16. Thus the population polynomial has degree at most six and cannot be identically zero: its integer populations in 0..17 would then make E completely layered, already ruled out. Every empty or full plane is a root, so f+e≤6 and h≥11+f.

Optionally also record the full low-moment implication. From the identity, for every a+b≤9, the homogeneous polynomial in the two transverse coordinates of d,
    sum_(e in E) (d·e)^a α(e)^b,
vanishes at all ≥8 indicated projective d for a Wang shadow and at all ≥11 indicated d for a triangle shadow. A nonzero binary form of degree a has at most a projective roots; hence all global degree≤7 moments vanish in the first case and all degree≤9 in the second (expand by binomial coefficients <17). This is an additional necessary condition, not a proof that all \(f\le6\) branches are excluded.

## Replay

Copy the contents of verify-full-normal-153.cjs as verify-full-normal-153.cjs, then run Node on the file. Compare its two JSON output lines with FULL-NORMAL-EXPECTED.jsonl. Optional --optional-allowed10 runs the stated relaxed control and prints a third JSON line. No package dependencies. The companion primary sources are the [Wang paper](https://arxiv.org/abs/2609.20495v2), [Tao's Fourier bound](https://arxiv.org/abs/math/0308286), and the cited [earlier 170 computation](https://github.com/ConfusedDuckCollectibles/Research1/tree/41c9dd1d4aa3c47921ad6a1179548d524f410f3f/discoveries/fuglede-f17-170). The weighted blocking and no-full/no-multiset-shadow gates are separate dependencies for future work, not used here.
