# F17 cubed, cardinality 102: exact K11 normal forms, Boolean atlas, and 12-plane reciprocity

Private exact continuation of FIVE-LINE-AND-RICH13.md and WEIGHTED-K12.md. Throughout: line cap4, plane cap12, uniform-pencil max11, lower bound six on every uniform pencil, and max pencil at least10. None of the results below, including any subsequent weighted quintic census, is by itself a full exclusion of 102.

## The weighted normal form and degree strata

Fix an 11-uniform pencil and project along its annihilator. The weighted projected occupancies w(x,y) are integers. With seven exceptional labels s_i and profiles g_i of mass102 and cap12, the Radon identity is
  Σ_i g_i(y−s_i x) = 36+17w(x,y).
There are no values beyond w=2 because 7·12=84. No assumption of injectivity is needed for this identity or bound. The exact inverse test is that the left side is 36,53,70 at all sites; uniform and exceptional profiles are then explicitly reprojected. Its mean weight is 102. Its variance in units34 is
  Σ_i (Σ_t(g_i(t)−6)^2)/34 = 33 + #doubled sites
for legal w (standard all-directions pair count).

Work in a finite normal-label chart; normalized coefficient of t^j is c_ij/W_i where W_i=(∏_{h≠i}(s_i−s_h))^-1. By Vandermonde cancellation it is the evaluation of a polynomial of degree≤5−j, or the corresponding binary homogeneous form under projective recharting. Values 0..12 are all least residues. No nonuniform degree0 or1 is possible at mass102. A centered degree2 is impossible by the preceding exact capped catalog (WEIGHTED-K12.md). The new cap12 census gives 32 centered cubics (minimum variance units7), 368 centered quartics (min4), 6304 centered quintics (min3). All 31,824 seven-label subsets in PG(1,17) split into ten PGL orbits, constructed from unit translations, multiplication by3, and inversion. A finite representative is chosen for each.

The exhaustive gauges for each degree branch are:

* **Cubic only.** The top normalized polynomial A(s) has degree≤2, no root on an exceptional axis. Common coordinate dilation normalizes its first nonzero coefficient to1 because 3 is coprime to16. That gives exactly 202 candidates per orbit whose values at all seven labels are nonzero. Translation kills the normalized degree2 coefficients at two chosen distinct labels (the local linear translate effect is 3A(s) times an arbitrary affine expression). Therefore these coefficients are (s−s_0)(s−s_1)(d+es), with d,e arbitrary. Every corresponding local response is a centered cubic composed with the prescribed shift. This covers all weighted cubic pencils.
* **Quartic top, possibly a single cubic.** The leading normalized linear form has a unique projective root r, which can be any of 18 axes. Use evaluations λ if r=∞ and λ(s−r) otherwise. Common dilation selects λ=1,3,9,10 up to fourth powers. Select two exceptional labels with nonzero leading coefficient, and kill the normalized degree3 values there by translation. The normalized cubic is then γ(s−s_a)(s−s_b). If r is exceptional, its local degree is exactly3, require the cubic coefficient there nonzero, and allow all possible local translates of both centered cubics at that lead. At each quartic site, the shift of its centered local row is fixed by its cubic coefficient, since the shift creates 4·(lead)·shift. There are 1196 root/phase/γ gauges per mask. The residual normalized degree2 coefficient is allowed to be any cubic polynomial.
* **Quintic top.** All seven have degree5, with normalized constant top coefficient. A common scale normalizes it to1 (gcd(5,16)=1). Translation kills the entire normalized quartic affine polynomial. Exhaust all 17³ normalized cubic coefficients, expressed as a quadratic in the label. The normalized quadratic coefficients again must form a polynomial of degree≤3.

For the degree2 interpolation in the last two branches, choose any four distinct finite labels as pivots. Enumerate feasible choices at those and determine the remaining three by interpolation, filtering empty local buckets. The sort used by the small run chooses more restrictive pivots first, but is only a change of evaluation order; the interpolation cache uses the entire coordinate permutation. For each such prefix choose all profiles at any five labels. The exact two constraints on linear coefficients, Σ_i c_i1=Σ_i s_i c_i1=0, uniquely determine the remaining two linear coefficients. Finally Σ_i c_i0=36 mod17 fixes the constant-sum congruence. Reconstruct every candidate as the integer Radon grid and reproject all true survivors. For Boolean mode only, use exact lower bounds on variance units for a suffix to prune impossibility of total33; all admissible Boolean models meet that total necessarily. Integer 0/1/2 Radon acceptance plus total variance33 is exactly a Boolean grid. The weighted cubic and quartic modes do not use a Boolean energy assumption.

## Exact local results already complete

Weighted cubic: 583,780 gauge prefixes across ten orbits, 74,723,840 raw local tuples, 17,702 full modular matches, no legal integer grid.

Weighted quartic, including the cubic-root exception: 26,199,771 quadratic-stage prefixes, 1,840,466 full modular matches, no legal integer grid.

Boolean quintic: all 49,130 outer seeds across ten orbits, 1,736,316 energy-compatible quadratic-stage prefixes, exactly two exact-energy fully modular/legal/reprojected models. Cubic-only is absent in Boolean mode by its energy floor49>33. Quartic (all 39,772 energy-compatible quadratic-stage prefixes) is already independently empty in Boolean mode, and also absent by the full weighted run. The two raw Boolean normalized models have supports:
  Q1: {0,1,2,3,4,5,8}, peak list (11,10,11,10,11,10,10);
  Q2: {0,1,3,4,5,6,9}, peak list (12,12,12,12,12,10,10).
Both grids and complete coefficients are in K11-BOOLEAN-EXPECTED.json. The “modular” counter in Boolean mode is before exact energy rejection, after lower-bound energy prunings; only the “energy” counter has full exact energy. An exact local grid is not an ambient 3D spectral pair.

## Reciprocal geometric exclusion of Q2 and every 12-plane driver

If a nonuniform normal α of E induces an injective A projection with K11, it is one of Q1,Q2 up to quotient changes. A 12-row of Q lifts to an actual cap4 12-point planar set of A, in a plane with α as a missing direction; the global cap K≤11 bounds its determined directions by11. The planar graph enumeration in K11-PLANE-MARKS.cjs covers every such 12-point chart: the possible 12-row abscissa AGL masks are
  4095,7935,8063,8127,14327,14331,15351,15615.
But Q2 has rows of types 12271 and 23807, so Q2 cannot occur as such a projection of a spectral mate. Q1's peaks are≤11.

To rule out an actual size12 E plane as a driver of Q1, first mark an actual four-line ℓ within that plane, with direction v. Its pencil has occupancy 102+17·4=170, and with plane cap12 the number k of uniform normals through it satisfies 6≤k≤7, from 170≤216−6k. Since v∈D(E), the 17 A sections with normal v all have six points. They each have line cap4 and their directions are contained in the same set of k permissible rays. Projection of these same 17 sections along α gives the regular marked v-family of the chart Q1. In a common graph chart with vertical axis α, their abscissae must all admit one shared palette with k=6 or k=7 directions. Abscissa translations and common scaling of coordinates preserve palettes, so the per-row AGL orbit test suffices as a necessary condition. This is the same marked-row logic as FIVE-LINE-AND-RICH13.md.

The exact planar census independently exhausts:
* (6 points, cap4, ≤6 directions), 49 abscissa orbits and49 palette orbits, 173 nonempty cells/304 heights;
* (6 points, cap4, ≤7 directions), 49×75, 2,023 cells/5,198 heights;
* (11 points, cap4, ≤11 directions), 49×49, 824 cells/1,600 heights;
* (12 points, cap4, ≤11 directions), 25×49, 66 cells/90 heights, **all** exactly10 directions and each with two or three marked four-lines (16/74 of the heights respectively).
As before, choose an actual missing direction as vertical; normalize abscissae by AGL, remaining palette by shear/equal normalization, and the first height by translation; enumerate all remaining height assignments by exact MRV and pairwise slope/line-cap checks.

In Q1, **no** regular family has a shared 6-direction palette across its 17 rows. The marked directions that admit at least one common 7-palette are 6,7,9,10,11,13,14,16,∞. There are exactly two normalized size12 precursor graphs with Q1's seven missing slopes. Both have a marked four-line outside that permitted list (the expected file records all actual marked directions, not merely the summary). Thus **no 12-plane can induce Q1**. A positive control survives: eight of 14 normalized size11 precursor graphs at Q1 pass all marked-direction tests; their marked four-lines, if realized, must have k=7. This is not a spectral witness.

Therefore **every actual 12-plane induces K10 in the opposite Boolean projection**: every size12 section determines exactly ten directions, forcing a lower bound of10, while K≤11 and the K11 Boolean case now fails. This claim does *not* assert that a 12-plane never occurs, or that all K11 axes are induced by 12-planes. The chart Q1 can survive when induced by an 11-plane, and its other possible normal drivers and genuinely weighted quintics are separate questions.

## Files and how to replay

Strip standalone Markdown fences before running. On Node:
  node K11-ATLAS.cjs boolean
  node K11-ATLAS.cjs cubic
  node K11-ATLAS.cjs quartic
  node K11-PLANE-MARKS.cjs K11-BOOLEAN-EXPECTED.json
Compare corresponding expected files. The optional weighted-quintic entry point is node K11-ATLAS.cjs quintic ORBIT START END, using exact half-open outer seed range. Choosing orbit 0, start 0, end80 agrees between two differently ordered implementations (1,172,438 degree2 prefixes, 11,257 modular, zero true grids). Additional weighted-quintic coverage is recorded separately when available; never infer a global negative result from incomplete shards.
