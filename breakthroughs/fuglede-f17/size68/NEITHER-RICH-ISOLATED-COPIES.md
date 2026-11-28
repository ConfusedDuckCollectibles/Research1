# Neither-rich size 68: exact nonorthogonal projected-copy atlas

Private, 28 November 2026. Work in the neither-rich size-68 problem in F17³. Use NEITHER-RICH-K10-REDUCTION and NEITHER-RICH-CYCLE-TOMOGRAPHY. A normal is high when some affine plane of that orientation contains ten or eleven actual marks. There are no perpendicular high normals across the two mates. If both mates have high normals, choose one actual high section on each. The paired affine projected shapes and their projective pairings are completely enumerated below, not merely their initially allowed direction palettes. This note alone does not split height lifts.

## 1. Geometry of the two charts

Let α (in the A copy) be the normal to the selected section of E, and β (in the E copy) the normal to the selected section of A. Because α·β≠0, the physical E direction space is ker(α) direct sum span(β), and the physical A direction space is ker(β) direct sum span(α). The Boolean quotient of E along β can be viewed in ker(α) by this splitting, and A likewise. Thus the actual chosen sections project bijectively and affinely onto subsets P_E of Q_E and P_A of Q_A. The two full quotients each have one of exactly the retained grid types 14 and 15, zero-based in NEITHER-RICH-K10-ATLAS-EXPECTED. Their plane peaks nine permit precisely the nonperpendicular setup; no opposite perpendicular high plane is allowed. The two tangent spaces pair nondegenerately, with some invertible two-by-two matrix B in the fixed quotient gauges.

For each quotient its 10 regular normal directions form U(Q), represented by (−s,1) at finite slope and (1,0) at infinity. An actual size-ten or eleven planar section determines at least ten directions by the complete planar atlas. Thus the spectral requirements in horizontal coordinates are equalities:
    B^T D(P_E)=U(Q_A),     B D(P_A)=U(Q_E).
Every matrix is considered modulo nonzero scalar, since these equations use only directions.

## 2. Enumerate actual planar copies before pairing

For each model type enumerate every cap-four planar graph on a 10- or 11-site domain with the exact regular direction palette in the orientation used by its reciprocal state. The prior shape generator is retained here: the marked vertical direction is chosen missing, the x-domain is taken up to affine normalization (with the same nonzero scaling applied to y so slopes do not change), and a y translation fixes the first assigned root. The generator exhausts all allowed pair slopes and checks collinearities. It gives 47 size-ten and three size-eleven normalized shapes for 14, and 35 and two for 15. Deduplication under actual affine equivalence leaves 32+2 and 13+1 classes respectively. Affine shape equivalence is safe here because the next operation tries every affine embedding and then computes the direction palette of the embedded shape afresh.

For each class choose three affinely independent source points and express all other coordinates as their affine barycentric coefficients. Try every ordered noncollinear triple of points in the actual target Q as their images. That uniquely determines the affine map. Retain its image precisely when all remaining points lie in Q. Before adding it, recompute all pair directions and all line caps directly. Deduplicate by the actual projected site set. Resulting distinct copy counts, in the order (target quotient, source shape type), are

    (14,14) 1750   (14,15) 1556
    (15,14) 2440   (15,15) 1006.

For each of the four chart pairs, scan all 4,896 invertible projective matrices B (first nonzero matrix entry 1). Look up the exact two required palettes on the actual copy tables. A count below is the number of ordered pairs of actual distinct projected site sets *with the indicated matrix label*, not a count of geometric isomorphism classes. There can be repeated pairs under different B.

    grids       admissible B     10:10   10:11   11:10   11:11
    (14,14)         174           18968    1872    1872     288
    (14,15)         104           27464       0    1216       0
    (15,14)         104           27464    1216       0       0
    (15,15)         224           59568    1920    1920      64

Thus both-eleven, if possible, must use equal type. The union of every possible both-high copy on one side is 996 size-ten plus 48 size-eleven copies on Q14, and 844 plus eight on Q15. For solely the both-eleven branch, it is just twelve copies on Q14 and eight on Q15.

## 3. Exact orbit coverage used by the both-eleven proof

Both grid fixtures are centrally symmetric about zero and have no affine line with 17 points. Therefore any affine automorphism fixes zero: its image would otherwise give a second centre, and composing the two central symmetries gives a nonzero translation, whose orbit is a full line. Find every linear stabilizer by trying the images of a fixed independent pair of grid points and testing all points of the actual grid. This yields groups of order four and eight for 14 and15. The compatible all-copy orbits are respectively 263 ten-site plus twelve eleven-site, and 121 ten-site plus one eleven-site. Restricting to actual both-eleven candidates, the corresponding orbit counts are three of size four on Q14 and one of size eight on Q15. Actual affine-coordinate choices within these orbits do not change the necessary moment proofs in NEITHER-RICH-BOTH11.

The standalone NEITHER-RICH-ISOLATED-COPIES.cjs source embeds the two frozen grid fixtures and reconstructs the whole catalogue, emits exact counts, all compatible orbit representatives, and the raw both-eleven copy lists, and took about 24 seconds in V8. Match its exact JSON output, not rounded or source-only direction stats. This is a conditional atlas: the 10/10 and 10/11 physical lifts are not eliminated. No external action.
