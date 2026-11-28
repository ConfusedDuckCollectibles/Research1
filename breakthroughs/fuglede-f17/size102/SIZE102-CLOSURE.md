# There is no 102-point spectral pair in F17 cubed

Private completed proof candidate, 2026-11-26. Requires independent audit before release. This excludes one cardinality, not the full F17^3 Fuglede conjecture; sizes 34 and 68 remain outside this note. No publication or novelty priority claim is made.

## Dependencies and notation

Use dual vector spaces E⊂V and A⊂V*, both of size102, with D(E)⊂U(A), D(A)⊂U(E). U means a projective normal for which every parallel affine plane has six points. The pairing convention and line cap arguments are those of [Fallon–Mayeli–Villano](https://arxiv.org/html/1902.02936); the closest published high-moment method is [Ferguson–Iosevich §13 for F11](https://arxiv.org/html/2610.30712v1#S13).

Previously established private dependencies:
* STRUCTURE.md: initial nonlayered cap/pencil exclusions, and max uniform-pencil size at least10 in each member (weighted blocking argument).
* SIX-LINE.md and MOMENT10.md: all mixed moments through total degree10 vanish and **every** projective pencil of U has at least six uniform directions. Thus each actual plane-population profile has least-residue polynomial degree at most5 when its cap is <17.
* FIVE-LINE-AND-RICH13.md and WEIGHTED-K12.md: line cap4, plane cap12, and maximum uniform-pencil size ≤11, including noninjective projections.
* K11-ATLAS.md and K11-WEIGHTED.md: every putative K11 pencil is injective and affine-equivalent to the single exact chart Q1; any Q1 has two actual 11-plane rows with projected abscissa AGL mask6079, each forcing a Boolean K10 opposite projection. Every actual 12-plane also forces a Boolean K10 opposite projection, by the K11 marked-row exclusion. These statements are also the only K11 dependencies used here.

A chart on a pencil is the quotient projection along its one-dimensional annihilator. Let w(x,y) be its integer fiber count. For a K10 chart, let S={s_i} be its eight nonuniform line-normal labels, in finite coordinates with row forms y−s_i x. Radon inversion is
  Σ_(i=1)^8 g_i(y−s_i x)=42+17w(x,y).                                      (1)
Each actual profile has total mass102. If plane cap≤12, there are no count lifts, so least residues equal actual counts. The exact variance identity, in units34, is
  Σ_i q_i= [Σ_i Σ_t (g_i(t)−6)^2]/34 = (Σ_(x,y)w(x,y)^2−36)/2.
This follows by counting pairs in all 18 line directions, or from the earlier weighted second moment. For Boolean charts the target is33. Under cap10 equation (1) gives w≤2, so the weighted identity is Σ_i q_i=33+#doubles, not necessarily33.

The normalized degree-j coefficient of g_i is its actual residue coefficient divided by W_i=(∏_(h≠i)(s_i−s_h))^-1. The positive-degree part of (1) is zero modulo17. Vandermonde kernels, established in STRUCTURE.md and K11-ATLAS.md, say these normalized coefficients form a polynomial of degree≤6−j, which is a homogeneous binary-form condition under projective recharting. Moments through degree10 prohibit actual degree6; this matters in every K10 computation below. Nonuniform constant and affine profiles of mass102 are impossible (genuine affine has mass136; actual cap<17); there are no degree2 profiles already by the earlier cap12 catalog.

## Exhaustive K10 gauges

These apply both to the first Boolean cap12 sub-atlas and to the final weighted cap10 atlas. Use complete PGL orbits of the eight exceptional labels S, and finite representatives; see scope below.

For the quintic-top branch the normalized leading coefficient is nonzero binary linear, and under a common dilation one can make it A(s)=1 if its root is ∞ and A(s)=s−r for its root r∈F17, since the fifth-power map on F17× is bijective. It suffices to consider one root in each orbit under the full projective stabilizer of S: move the root by an automorphism of S, then normalize the new scalar and translation again. For each representative choose two distinct nonroot exceptional labels s_0,s_1. A quotient translation changes the normalized quartic coefficient at each by 5A(s_i) times an arbitrary affine expression in s_i. Hence kill the two values, so the full normalized quartic is B(s)=γ(s−s_0)(s−s_1), γ∈F17. Each quintic row is its centered polynomial evaluated at the uniquely prescribed shift B(s_i)/(5A(s_i)). At an exceptional root r, a nonzero B(r) allows a quartic, with every local shift of each centered quartic at that lead; if B(r)=0 it allows a cubic, and the local list includes every centered cubic lead and every shift. There is at most one lower-degree exception. Every translation used is a change of actual quotient coordinates, not selective shifts of chart rows.

For the quartic-top branch used in this note, all eight are quartic: in the first Boolean cap12 case a cubic would already make the variance at least 7+7·4=35>33 (cubic minimum7 units, quartic minimum4); in the final cap10 case there are no cubic profiles at all. Thus the normalized quartic coefficient A is a quadratic polynomial with no zero on S. The first nonzero coefficient is normalized to one of 1,3,9,10 (representatives modulo fourth powers) by a common dilation. Kill the normalized cubic values at two labels s_0,s_1 using translations; the remaining normalized cubic is (s−s_0)(s−s_1)(d+es) with d,e∈F17. This fixes each row shift. The pure cubic-top case is impossible in Boolean cap12 by the variance floor 8·7>33, and at cap10 by the empty local cubic catalog.

The candidate series supplies capped, centered polynomial rows by exact evaluation, mass check and least residues. The unknown normalized cubic coefficients in the quintic branch have degree≤3 and may be enumerated by their evaluations at four distinct labels. The unknown normalized quadratic coefficients in either branch have degree≤4, so use five. All other values are determined by interpolation; ordinary prefix minimum variance is an exact necessary bound. Once the eight buckets have their high coefficients fixed, choose profiles at six labels; the remaining two actual linear coefficients are uniquely determined by Σ c_i1=Σ s_i c_i1=0. Check Σ c_i0=42 mod17 and exact (1) at all 289 sites. Every accepted grid is explicitly reprojected into all eighteen directions. These are finite exhaustive tests, not solver-based exclusions.

## 1. Three K10 mask orbits cover the rich drivers at cap12

A 12-point actual section determines exactly ten directions (the cap4/≤11 planar atlas from K11-ATLAS.md, recomputed in the new geometric verifier). Its opposite chart has K10. Its eight missing directions are therefore exactly the eight exceptional labels of the chart. Similarly, each of Q1's two mark6079 11-point drivers determines exactly ten because its opposite K10 was previously forced and an 11-point cap4 plane cannot have at most nine directions.

A complete planar check normalizes one missing direction to vertical, its finite palette up to affine changes of slope, the abscissae up to AGL and first ordinate to zero; the MRV recursion exactly checks every remaining height choice, including all secants and cap4. For 12 points there are 14 normalized heights at ≤10 directions and 90 at ≤11; all actual direction counts are exactly ten. The eight missing directions of the 12-point shapes occupy three PGL orbits, of sizes 306,612,2448. For the marked 11-point shape normalize Q1's projection axis to vertical (it is missing) and fix abscissa orbit6079. The three qualifying heights have palettes in precisely the first two of those orbits (2 heights in the 306 orbit, 1 in the 612 orbit). Consequently these three chart masks suffice; nothing is assumed about general K10 projection axes outside these marked/size12 drivers.

Run the preceding complete gauges on those three masks, Boolean energy33. Cubic is impossible by floor; quartic-only, including all candidates whose total local lower bound is ≤33, has zero modular matches. For quintic-top, the three projective stabilizers have orders16,8,2 and respectively 3,3,10 orbits on the 18 possible roots, giving 51,51,170 gauges. All 272 gauges finished. They give 8,418,121 degree3 interpolation prefixes, 20,808,386 degree2 prefixes, 22,299 modular matches after lower-bound energy pruning, and exactly eighteen exact-energy legal grids (4/0/14 by orbit). Every local grid has at least one peak12 direction. The exact 56 shard intervals, per-orbit counts and literal grids/polynomials are stored. A local grid is not by itself a 3D witness.

## 2. Eliminate all K11 and all size12 planes by reciprocal marks

A size12 row of any of the above Boolean charts is the projection of an actual 12-plane along a missing direction, since the chart is injective. The abscissa AGL orbit must be one of exactly
  4095,7935,8063,8127,14327,14331,15351,15615
in the complete 12-point actual geometry catalog. In the two marked6079 driver orbits, all four local grids of the 306 orbit have an incompatible actual size12 row, and the 612 orbit has no model. Thus no Q1 can exist, since its two compulsory 6079 drivers require one of those charts. There is no K11 pencil.

Across all three chart orbits, seventeen of the eighteen grids fail one or more actual 12-row domains, leaving only the chart Q* with exception set {0,1,3,4,5,6,7,9}, quintic-root gauge r=1, γ=13. For an actual 12-plane P driving Q*, the predecessor planar graph search for those eight prescribed missing slopes has exactly one normalized shape after recording the marked four-lines, namely
  (0,0),(9,1),(7,3),(2,4),(6,5),(15,6),(9,7),(1,8),(5,9),(0,10),(15,12),(7,13).
The verifier also checks that each of its four-lines at directions 13,14,16 is consistent with at least one common 6/7-direction palette across the 17 opposite six-rows. This marked common-palette check is a necessary consistency gate as in K11-ATLAS.md. It uses the fact that a four-line's pencil has at least6 and at most7 uniforms by 170≤216−6k. This lone relaxed precursor is not a witness.

The chart Q* has only two size12 rows, at (s,t)=(3,3),(4,11), with abscissa AGL masks 8063 and 4095. Take either rich normal β. The corresponding actual 12-plane in the projected member induces an injective opposite K10 chart, which itself must be Q* by the same driver and row constraints. The opposite E chart contains a literal 12 row from the **same** original P, projected along β. For the unique driving P precursor this projected domain is mask14331 for both β directions. Neither 8063 nor4095 equals14331, contradiction. The coordinate normalization of each quotient is independent but the reported 1D AGL domain is invariant, so no simultaneous arbitrary orientation is assumed. Consequently neither mate has a size12 plane.

Now with plane cap11, a four-line would require 170 incidences, but its pencil has at least six uniform normals; its occupancy is ≤6k+11(18−k)≤168. Thus line cap3. An actual 11-point section can determine at most10 directions because K11 is gone. The complete 11-point cap4/≤10 atlas (138 normalized heights) has a four-line in every shape, verified before imposing cap3; hence such a section does not exist. Both plane caps are now10. Since each mate has max K≥10, some K10 pencil still must exist.

## 3. Exhaustive genuinely weighted K10 at cap10 is impossible

The new local cap10 catalog is very small:
* no centered cubic of mass102;
* 28 centered quartics, at variance units4 or5;
* 224 centered quintics, at units3,4 or5.
This exhausts all 16·17^(d−1) centered coefficient choices for each exact degree d (nonzero lead, coefficient at d−1 centered to zero, exact least-residue cap10 and mass102); no lower degree was previously possible at cap12. Therefore the weighted cap10 sweep can use only the vacuous sum upper bound40. In particular it does not fix Boolean energy; at modular matches it only demands the necessary lower bound33 and exact Radon allowed values42,59,76 (the final count actually vanishes before needing either check). The cap10 class includes any hypothetical projected integer support with multiplicities, even if no 10-point driver is known.

Now cover **all** 43,758 eight-label subsets of PG(1,17), in 17 PGL orbits by translations, multiplication by3 and inversion. Run both exact normal-form branches above. The stabilizer for each chosen mask is exhaustively generated by all nonsingular 2×2 matrices with first nonzero entry normalized to1 that preserve the mask. All root representatives of each stabilizer are checked.

Observed exact counts:
* Weighted quartic: 393,618 leading/translation gauges, 4,775 compatible degree2 interpolations, **zero** full modular matches.
* Weighted quintic: 2,890 root/translation gauges, 7,717,344 compatible degree3 interpolations, 12,474 compatible degree2 interpolations, **zero** full modular matches.

Hence no K10 pencil can occur after cap10, contrary to the previously proved lower bound. This excludes both members of any hypothetical 102-point spectral pair.

## Reproduction

Strip the Markdown fences from the saved code/data, using the filenames without .md:
  node K10-MARKED-ATLAS.cjs quartic
  node K10-MARKED-ATLAS.cjs quintic ORBIT START END
  node K10-MARKED-GEOMETRY.cjs K10-MARKED-EXPECTED.json
  node K10-CAP10.cjs all

The marked atlas has orbit indices 0,1,2 and complete half-open ranges [0,51), [0,51), [0,170), recorded in K10-MARKED-SHARDS.json. K10-MARKED-EXPECTED.json holds full expected outputs and all 18 witness grids. The geometry verifier independently reprojects each literal grid, recomputes driver masks, and produces K10-MARKED-GEOMETRY-EXPECTED.json. The final cap10 entry point accepts a single orbit index instead of all if desired; output is compared to K10-CAP10-EXPECTED.json. Both runs completed their full stated ranges before fixed process deadlines; no truncated output or solver timeout enters the proof. The separate raw-coefficient meet-in-the-middle verifier `node K10-CAP10-INDEPENDENT.cjs [orbit-index]` agrees across all 17 orbits with 393,618 quartic gauges, 2,890 quintic gauges, 7,717,344 quintic cubic agreements and zero full modular tuples in both branches. `K10-CAP10-INDEPENDENT-EXPECTED.json` records its per-orbit outputs. It uses the same local profile and projective gauges, but checks the remaining coefficient conditions by an independent 4+4 join rather than interpolation and a last-two linear solve. Keep all artifacts private until documented independent audit.
