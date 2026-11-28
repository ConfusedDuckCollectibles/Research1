# Neither-rich size 68: no orthogonal pair of high normals

Private exact continuation, 28 November 2026. Let (E,A) be a hypothetical 68-point spectral pair in F17³ with affine plane cap eleven in both mates. Call a projective normal high when at least one of its physical planes contains ten or eleven points. **No high normal of E is perpendicular to a high normal of A.** Therefore every actual high plane induces only the opposite-mate peak-nine Boolean chart, one of grid indices 14 or 15 in the frozen cap-eleven K10 atlas. The statement does not imply that isolated high normals are absent, and neither-rich and size 68 remain unresolved.

## 1. Geometric hypothesis already established

Use NEITHER-RICH-K10-REDUCTION and its reciprocal finite stage. It proves: a nonisolated high normal on either side has exactly two mutually distinct high neighbors on the other side; none of the normals in such a connected component carries an 11-plane. The graph of high orthogonality is bipartite; two different normals on one side have at most one common orthogonal normal on the other side. Consequently each nontrivial component would be a cycle of length 2k, k≥3.

Fix one hypothetical component. Label its E plane normals α₁,…,α_k in cyclic order, with α_i and α_{i+1} adjacent to the A high normal β_i. Here α_i are vectors in the A copy and β_i are vectors in the E copy, so evaluation x_i=e·α_i is a linear functional on physical E, and β_i lies in the common kernel of x_i,x_{i+1}. Since β_i is high on A its direction is nonuniform on A and hence is not in D(E); projection of E along β_i is injective.

On each such projection the two exact high row normals are the functions x_i,x_{i+1}; there cannot be any others. The only retained grid types for a nonisolated normal are grid 5 and grids 37/41 (the latter equivalent by the explicitly verified matrix [[4,2],[15,13]]). In grid 5 each of the two high profiles has exactly one level of size ten. In the other type both have exactly four such levels. Along the cycle the number of size-ten α_i planes is read from both neighboring projections and must agree. Thus all the projections of E along the β_i in this component are of the same type. No assumption is made on whether the other member has the same type: the exclusion tests one side alone.

## 2. Normalize each 1D level profile once

For fixed type, let q be its standard grid with the two high slope labels s,t. In canonical quotient coordinates (u,v) form the pair table (v−su,v−tu) on q. The second axis may be rescaled to make its integer 1D profile coincide with the first; the exact multipliers are 2 or 15 for type 5, and 1 or 16 for type 37. If axes are interchanged the table is transposed. The resulting common profile g has as its entire 1D affine stabilizer just t↦t and t↦−t, as checked on all 272 maps. In particular its centre is unique. The independently normalizable g profiles can therefore be used on each physical coordinate once for all its incident pair tables. They do not imply that these centres for four dependent physical coordinates are values at one common physical point.

After this normalization each pair table is one of exactly two matrices regarded as 68-element subsets L₀,L₁ of F17²: take the two axis orders and all independent signs, checked directly. Either single-axis negation interchanges L₀ and L₁. Thus along an open path one may flip signs on individual coordinates successively to make every edge L₀; no such assumption is needed for a cycle.

## 3. The six-cycle: all coordinate pair lifts fail

In k=3, the three α_i are independent. Otherwise all would be orthogonal to one common β_i, contradicting its exactly two high neighbors. Center and scale the three level coordinates as above (an invertible affine system). The three projected sets are exactly the three coordinate pair images (x₁,x₂),(x₁,x₃),(x₂,x₃), each with 68 distinct marks from L₀ or L₁ of the one fixed type. Full physical E would give a partition of their 204 labelled pair edges into 68 triples: each compatible (x₁,x₂,x₃) covers one edge in each projection and none may repeat. Conversely an exact cover of these labelled edges is exactly a physical set with these marginal projections, before any spectral constraints.

Test all 8 sign choices per type. Type 5 every case already has 12 labelled edges unsupported by any compatible triple. Type 37 every case exhausts its exact-cover DFS in 5 or 6 nodes, no cover. All 16 normalized six-cycle cases are impossible.

## 4. Every longer cycle has an impossible three-edge path

Take four consecutive distinct high normals α₁,…,α₄. Every triple among them contains an adjacent pair; if dependent, their common β would therefore acquire a third high neighbor, impossible. The normalized first three coordinates are thus independent affine coordinates on E. The fourth is
    x₄ = a x₁ + b x₂ + c x₃ + d,
where a,b,c≠0 and d is unrestricted; this explicit offset is needed because the four profile centres need not lie at a common physical point. All three pair projections (x₁,x₂),(x₂,x₃),(x₃,x₄) have one fixed type, and can simultaneously be gauged to L₀ along this path. All possible a,b,c,d continue to be permitted after the sign gauge.

Exhaust each of the 16³·17=69,632 choices in each type. A possible point (x₁,x₂,x₃) covers exactly the pair edges in these three projections, with x₄ computed from the affine formula. Before exact cover, test that every pair edge has some supporting point, first in the first projection, then in the second and third; these are safe and independent necessary tests. Thereafter exact cover exhausts all ways to use each labelled edge exactly once. On every complete cover an independent direct reprojection checks the same three grids and verifies all peak counts by testing the 307 projective plane normals and each level.

    type   affine choices   all pair edges supported   exact covers   peak distribution among covers
     5         69,632                 129                   44        18:1,20:6,21:8,22:4,36:1,44:8,68:16
    37         69,632                  22                   17        52:1,68:16

Every computed peak exceeds the physical plane cap eleven. All covers incidentally have d=0, but this was an output, not a normalization. As an optional independent diagnostic, only 16 covers per type satisfy the known degree-seven moment equations, and all 32 of those lie entirely in x₁+x₃=0 in the chosen path sign gauge; no moment assumption is needed for the proof. This exhausts every possible even cycle length≥8, without assuming the existence of a shortest component or realizing ambient direction sets.

The exact-cover implementation chooses an uncovered labelled pair edge with fewest eligible triples, branches once on each eligible triple, and restores the coverage marks on return. Every exact cover has one such triple, so it is complete. There are just 3,535 and 1,202 path DFS nodes total by type, with no search cutoff. A single-plane ambient or line projection shortcut is not used.

## 5. Consequence and scope

All nontrivial components are impossible. Therefore every actual high normal must use a retained atlas chart with no high-row slopes, exactly grids 14 or 15. If X has an actual 10- or 11-plane, then every affine plane of Y whose normal belongs to the annihilator pencil of that X normal has ≤9 points. The X/Y high normal sets have no incidences across the pairing; they can still both be nonempty with all pairings nonzero. Neither the isolated-high branches nor the both-cap-nine case is proved impossible here.

Replay the standalone NEITHER-RICH-CYCLE-TOMOGRAPHY.cjs after removing only the .md storage suffix, compare to its exact JSON. The embedded grids are exactly the zero-based indices 5,37,41 in the previously frozen full K10 atlas output. Run time approximately 1.5 seconds in V8. No outward action or priority claim.
