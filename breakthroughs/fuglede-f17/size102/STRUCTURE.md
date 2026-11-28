# F17³ spectral cardinality 102: exact structural checkpoint

This is a partial, not nonexistence at size 102. Both members of any hypothetical spectral pair have affine line cap 6, affine plane cap 13, no six-full-parallel-layer representation, and maximum uniform pencil K in {10,11,12}.

## Setup and finite planar gates

Use dual copies of F17³. D(E) is the set of projectivized differences, and U(E) the projective normals whose planes all have size 6. Cyclotomic irreducibility and transposition of the spectral matrix give D(E)⊂U(A) and D(A)⊂U(E). [Fallon–Mayeli–Villano, Lemma 2 and Corollaries 1–2](https://arxiv.org/html/1902.02936) give line cap min(6,11)=6, plane cap 17, and a missing direction in every planar section.

In a pencil, project onto a 2D quotient along its annihilator. Write w for the integer multiplicities, K for the number of uniform directions in this pencil, and g_i for the L=18−K nonuniform profiles. The exact Radon rule is Σ g_i(ell_i(x,y))=6(L−1)+17w(x,y), since summing all 18 line masses through a site gives 102+17w. If projection is along a direction not in D(E), it is Boolean. In particular the projection of E along the normal to a size-not-6 plane of A is Boolean.

For L≥2, the reduced polynomials g_i modulo 17 have degree ≤L−2. Indeed the homogeneous terms of positive degree j must cancel; in coordinates with exceptional normal labels y−s_i x, this gives Σ c_{ij}s_i^k=0 for 0≤k≤j, where c_{ij} is the coefficient of t^j. All relevant binomial coefficients are nonzero. A full-column-rank Vandermonde rules out j≥L−1. For the remaining j, with W_i=1/∏_{h≠i}(s_i−s_h), the weighted coefficients c_{ij}/W_i interpolate degree ≤L−2−j; this is the usual Vandermonde kernel basis. If L=1, g_1=17w; L=0 is impossible since w would be 6/17.

Planar-atlas procedure: enumerate PGL orbits of k missing slopes with a representative containing infinity. Projection onto x is injective, so enumerate all possible x-domain masks up to x→ax+b, y→ay+c, which preserves all slopes. Vertical translation fixes the first point's height 0. Exhaust the heights with MRV and exact all-pair allowed slopes and line caps. Any larger missing set can be reduced to a k-subset. Thus the following exact tests cover all required planar sets:

|n|line cap|missing ≥ k|nodes|normalized models|
|--:|--:|--:|--:|--:|
|17|6|5|95,997|0|
|7|6|13|7,891|0|
|6|6|13|5,235|980|
|6|5|13|4,255|0|
|16|6|6|26,876|0|
|15|6|6|29,207|8, one orbit|
|14|6|6|98,431|72, one orbit|
|14|6|7|18,186|0|
|13|6|8|42,399|7|
|13|6|9|17,729|0|
|12|6|9|41,834|0|

## K≥15, K14, and no parallel full layers

For K≥15 the exceptional reduced profile degree is at most one. Any nonconstant linear profile already has least-residue mass 136, too large. A nonuniform constant residue with cap17 must have residue 0 and exactly six entries equal to 17; this forces six full parallel planes. This includes L=1 by the direct identity.

At K14 there are L=4 exceptions. If some exceptional profile is constant modulo17 we are already in the layered case. Otherwise all are quadratic. The leading coefficients are λW_i and the linear coefficients can be simultaneously centered by translation: their kernel has dimension two, and translation adds 2λW_i times an arbitrary affine expression in s_i. Over a centered quadratic, normalize lead to 1 or 3, enumerate all constants and every 0→17 lift at mass102. Square leads permit constants 2,4; nonsquare leads 12,14; none uses a lift. The product of the four leads is square (the signs from six unordered difference pairs cancel). The sum of constants must be 18≡1 mod17; all four square or two square plus two nonsquare cannot reach that residue. For all nonsquare leads it requires 12,12,14,14. Then w(0,0)=(52−18)/17=2. Hence K14 is layered or non-Boolean, independently of anything about other pencils. The weighted-k14 replay tests all three PGL mask orbits ×2 leading phases: 96 tuples, six constant matches, exactly two legal integer weighted quotients, both with peak multiset 14,14,15,15.

To exclude a layered E, let α be its layer normal. For every direction d determined in at least one full layer (at least 14 directions by the planar gate), a character b∈d^perp outside α has at least one nonzero Fourier mass within an E layer: d is the within-layer kernel of b. The Fourier function along b+rα is the order-17 transform of a nonzero vector supported on at most six layer positions. [Tao's prime cyclic uncertainty theorem](https://arxiv.org/abs/math/0308286) bounds its zeros by five; Fourier at α itself is nonzero. Hence at most five directions of d^perp are in D(A). Every A plane with normal d has at most six points by the seven-point gate, and six points at most five directions must be collinear by the six-point cap5 gate. Total102 forces every one of the 17 slices to be six collinear points. Thus in the pencil α^perp, A has K≥14. Projection along α is Boolean because α is nonuniform in E. K≥15 or Boolean K14 therefore forces A layered along some β⊥α.

Use pairing-adapted coordinates, with α the x evaluation on E and β the v evaluation on A. The two missing directions allow writing E={(s,f_s(z),z)} and A={(g_t(w),t,w)}, with s,t in respective sets of six and z,w ranging over F17. The ≥14 active directions d in E are (0,r,1), and each corresponding A slice rv+w=u is collinear. Thus g_t(u−rt) is affine in t on the six fixed layer values for each active r and each u. For any triple of layers t_j use nonzero barycentric coefficients c_j annihilating 1 and t. Let d0≥2 be the maximal reduced degree of the g_t, take a triple including one of that degree, and let a_j be their degree-d0 coefficients (zero allowed). For h=0,1,2 the u^(d0−h) coefficient of Σ c_j g_{t_j}(u−rt_j) is a polynomial in r of degree at most h with at least 14 zeros. Its r^h coefficient is a nonzero signed binomial times Σ c_j a_j t_j^h. Vandermonde forces all a_j zero, contradiction. So the g_t are affine, giving lines of length17, impossible.

This rules out layers. A 17-point plane in either member forces the other to have a Boolean quotient with K≥14, just excluded. We now have plane cap16.

## K13 and no 16-point plane

With cap16, every exceptional profile at K13 (L=5) has degree 2 or 3: constants would be uniform, and genuine linear residues have excessive mass. In the cubic case c_{i3}/W_i is constant λ≠0. A uniform scalar makes λ=1 because gcd(3,16)=1. Translation removes all quadratic coefficients by the same 2D Vandermonde kernel; weighted linear coefficients then interpolate degree≤2, checked from three labels against the other two. In the quadratic-only case the weighted quadratic polynomial is a homogeneous linear form whose root cannot be exceptional (otherwise degree≤1 there). Send the regular root to infinity, so affine masks exhaust the remaining gauge. For slopes transformed by s↦(as+b)/(cs+d), W_i changes by a common multiplier times (cs_i+d)^(L−2), while the degree-j coefficient changes by (cs_i+d)^j. This gives the asserted homogeneous degree L−2−j. Use square phases 1,3, then common translation normalizes the weighted linear coefficient to r s_i² with r∈F17. For any r the shift of each centered local profile is prescribed.

The weighted-k13 checker tests four cubic PGL mask orbits and 25 marked-root affine orbits ×2 phases. Integer allowed weights are 0..3 since 102+17w≤13·6+5·16. Exactly 274,509 tuples reach the constant step, 11,482 have the constant congruence, and two give exact weighted grids after checking every integer cell and reprojecting every profile. Both are non-Boolean and have a peak16. Since a 16-point section forces a Boolean quotient of the other member with K≥13, it is impossible. Both weighted K13 survivors therefore fail as well. We can now use cap15, and the only possible larger weighted pencil is K14 (its two models have peaks15).

## Boolean K12 and reciprocal no 15 or 14

For Boolean w of mass102 the sum of exceptional variances q_i=Σ_t(g_i(t)−6)^2 is 17(102−36)=1122: the sum of all 18 squared profile norms is 17Σw²+102². In the complete local degree≤4 catalogue, d2 min q=272, d3 min q=204, and d4 min q=136. There are no genuine linears or exceptional constants under cap15. With six exceptions at K12, not all can be degree≤3. All therefore have nonzero quartic lead λW_i. Use phases λ=1,3,9,10 and center the cubic terms by translation. Each q is a multiple of 34 (even by integer mass and g²≡g mod2, and divisible by 17 by summing its degree≤8 polynomial over the field). No q above 442=1122−5·136 can enter.

The boolean-k12 checker exhausts all ten six-exception PGL masks and four phases. Weighted quadratic and linear coefficients interpolate degrees ≤2 and ≤3 respectively. Prefixes use only lower bounds summing minimum compatible variances. Exact variance, constant congruence and every cell's integer identity (sum 30 or 47) are checked before direct reprojection. In aggregate 29,028 quadratic choices pass the variance pruning; 22,066 linear flows pass; 22,722 complete tuples are visited; 13,036 satisfy exact variance; 80 are valid Boolean models. The harmonic mask [0,3,4,5,6,9] has exactly 16 surviving models, all phase 10, each with three profiles peaking at 14 and three at 13, and no 15. The planar normalized mask corresponding to the same PGL orbit is 133171, with slopes 0,1,4,5,11,∞.

Every 14- or 15-point section forces a Boolean quotient in its mate with ≥12 uniform directions, exactly12 by the already excluded Boolean K≥13. By the planar atlas, its six-exception mask is necessarily harmonic. If E has a 15-rich normal d, A's harmonic quotient supplies three 14-rich normals β perpendicular to d. Each β in turn induces a harmonic Boolean E quotient and the profile at d must have peak≤14, contradiction. This rules out 15 and the two K14 weighted models. We now have K≤12 and cap14 globally.

To exclude 14, consider the 16 normalized harmonic grids. For each peak14 profile there are exactly two 14-point lines. In all 96 marked lines, taking x as coordinate along y=sx+v, the three missing abscissae are affine-equivalent to {0,1,3}, canonical bitmask11. This condition is independent of an affine coordinate change in the grid or along the line.

Take a 14-point E section P with normal d. The A quotient along d is harmonic. Its three peak14 normals form one of eight triples in the set of six missing slopes of P; they are actual directions β in E parallel to P. Each β is nonuniform in A, hence is absent from D(E); also it induces a harmonic Boolean E quotient because A has a 14-plane at β. Its injective projection of P is one of the marked size14 lines, so P's projected three-gap set must have affine bitmask11 in each of the three directions.

In the exact rich14-coupling checker, enumerate all transformations from the finite harmonic mask to the planar mask 133171 (24 distinct PGL maps), transport the eight peak14 triples, and enumerate all 72 planar 14-point shapes over their three AGL domain orbits. Identify graph point (x,h) with dual coordinates (−h,x): a finite missing-slope direction s represents the vector (−s,1), and quotient coordinate along that direction is h−sx; infinity gives x. Thus both the harmonic profile normals and planar missing directions transform by the same PGL matrix. For each planar shape compute those missing slopes for which the projected three-gap set has affine bitmask11. No such subset contains any of the eight transported triples. This contradicts the coupled necessity and proves cap13 for both members.

## Lower K≥10 by weighted blockers

Assume K(E)≤9. Let B be an inclusion-minimal 9-fold blocking subset of PG(2,17) minus U(E). Its points give injective A projections. The total projective profile variance of A is 28866 by point/pair counting; along the orthogonal pencil to each B point it is 1122 by the second-moment formula above. For b=|B| and k_d=|B∩d^perp|,

    Σ_d (k_d−9)q_A(d) = 102(11b−2547)≥0.

Thus b≥232, and [Bishnoi–Mattheus–Schillewaert Theorem 1.1](https://arxiv.org/pdf/1703.07843) gives b≤244. Minimality makes every B point lie on some 9-secant. Their number X satisfies 9X≥b and

    30X ≤ 307·14·15−29·18b+b(b+17)

by summing the nonnegative integer polynomial (k−14)(k−15). The last term is the second incidence moment. This excludes b243,244. For b232..242 the X ceilings are 37,36,35,34,32,31,30,29,29,28,27. The 9-secants retain at least 28866−102(11b−2547) variance; dividing by those X ceilings yields average at least 635 in every case. Under plane cap12 the largest possible variance is only 8·12²+6²−17·6²=576. So A has a size≥13 plane, whose directions number at least10 by the atlas, contradiction to K(E)≤9. Symmetry proves the lower bound in both members.

## Next exact gate and provenance

The same-m p=11 case of [Ferguson–Iosevich §13](https://arxiv.org/html/2610.30712v1#S13) and [Malikiosis 2023](https://link.springer.com/article/10.1007/s43670-023-00078-2) are the closest sources. The p=11 proof gets a six-blocker of uniform directions from an already available line cap5; that step does not transfer here without additional work.

A concrete next gate for line cap5: any size6 line in E has a pencil with ≤4 uniform axes under cap13 (204≤234−7K). The mate then has 17 six-point collinear slices using at most four directions, hence at least five parallel 6-lines. Any pair of such parallel lines forces at least 12 directions by Cauchy–Davenport and exactly12 by the global bound. Vosper implies their coordinate sets are arithmetic progressions with common step; the induced Boolean K12 mate quotient must be the finite six-consecutive-exceptions orbit, not the harmonic orbit. The other sharp continuation is actual 13-point sections: each induces Boolean K=10,11,12, and K10/K11 are already confined to three/six PGL mask orbits by the n13 planar check. None of these is a further exclusion yet.

Run Node on the five .cjs sources after stripping standalone Markdown fence lines. Expected summaries sit beside each source. All claims above are exact finite replays and deductions, with no solver cutoff or generic search.
