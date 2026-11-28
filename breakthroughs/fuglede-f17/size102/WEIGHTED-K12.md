# Size 102: no weighted K12 pencil after plane cap12

Private exact addendum to FIVE-LINE-AND-RICH13.md. **Conclusion:** every uniform pencil of either hypothetical 102-point spectral mate has K≤11, even for noninjective projections. By the previous weighted blocker lower bound in STRUCTURE.md, their maximal K is now in {10,11}. We do not exclude size102, individual 12-point planes, or K10/K11 here.

## Exact weighted setup

For a putative K12 pencil, project the full member along the annihilator of the pencil. The weighted planar projection w has integer fiber populations. There are six nonuniform line families, with actual profiles g_i of mass102 and each value 0..12 by the new plane cap12. In chart coordinates with distinct finite labels s_i and forms y−s_i x, the Radon identity is
  Σ_i g_i(y−s_i x)=30+17w(x,y).
This follows by counting the eighteen lines through a site, twelve profiles having constant value6. Thus w(x,y)≤2, from 30+17w≤6·12, and the left side must be 30, 47 or 64 at every site. No Boolean/injectivity hypothesis enters.

Reduce the six profiles modulo17 (least residues are actual integer entries). The Vandermonde cancellation in STRUCTURE.md shows that c_(ij)/W_i for the coefficient at degree j has binary homogeneous degree≤4−j, where W_i=1/∏_(h≠i)(s_i−s_h). In this finite chart it is polynomial evaluation of that degree bound. An exceptional constant is impossible at cap12 (only uniform mass102), and a genuine linear has full residue mass136. A quadratic can be centered by shifting its single argument; the exact local census exhausts all nonzero leads and constants and gives **zero** mass102 cap12 quadratics. The same local census has **32** centered cubic and **368** centered quartic profiles. There are no count lifts because 12<17.

## Two disjoint exhaustive branches

**Quartic somewhere.** The normalized top-degree coefficient is a nonzero constant in the projective label, so all six profiles are quartic with lead λW_i. The normalized cubic coefficient is binary affine; translating the two quotient coordinates adds 4λ times an arbitrary affine label expression, so both cubic gauge terms can be killed simultaneously. Choose one of the ten PGL six-exception masks. A common scaling of quotient coordinates normalizes the scalar λ to 1,3,9,10 up to fourth powers. The normalized quadratic coefficients are a quadratic polynomial of s; all 17³ choices are allowed. For each choice take the six relevant centered profile lists. Their linear coefficients satisfy Σ c_1=Σ s_i c_1=0 mod17 and their constants satisfy Σ c_0=30 mod17. Enumerate by a 3+3 exact join keyed by these three sums. Require the Radon identity pointwise with an integer w in 0..2, and explicitly reproject every surviving w into all eighteen line families.

**Cubic only.** All six have degree exactly3. Their weighted leading coefficient is a nonzero binary linear form. Its sole projective root is regular, else the corresponding exceptional profile would have degree≤2. Move that root to infinity; the remaining chart symmetry yields 49 affine orbits of six distinct finite exceptions. In this marked-root chart the leading weighted coefficient is a nonzero constant, and the cube map on F17× is invertible, so normalize it to 1 by common scale. The weighted degree2 coefficient is a quadratic polynomial of s; quotient translations add an arbitrary affine normalized term (since the cubic lead is W_i). Thus it has the form γ s². To use centered local cubic rows, evaluate each centered g(t) at t+γ s_i²/3. This gives exactly the required quadratic coefficient W_i γ s_i², and its linear and constant coefficients, used in the same three modular joins. Then apply exactly the same integer pointwise reconstruction and reprojection. These choices exhaust every root-marked cubic pencil.

Projective normalization uses homogeneous Vandermonde covariance under a fractional-linear label map (STRUCTURE.md, K13 normalization), and affine transforms fixing infinity do not move the marked regular root. All gauges are changes of quotient coordinates, so preserve integer occupancy.

## Replay and output

Strip Markdown fences and run node WEIGHTED-K12.cjs. The checker is standalone. Expected:
* centered caps: degree2 zero, degree3 32, degree4 368;
* cubic 833 prefixes, 53,312 unfiltered local profile tuples, 4 modular matches, 0 exact integer models;
* quartic 11,240 nonempty prefixes, 2,819,132 unfiltered local tuples, 472 modular matches, 0 exact integer models.

The modular matches are a useful positive relaxation control; the pointwise integer criterion is the exclusion, not absence of a search hit. This strengthens the previous rich13 cap proof without assuming a cutoff or any exact fixed prior Boolean K12 output. The nearest published ingredients are finite-field direction/weight reduction and vanishing-moment methods in [Fallon–Mayeli–Villano](https://arxiv.org/html/1902.02936) and [Ferguson–Iosevich](https://arxiv.org/html/2610.30712v1#S13).

A next scoped branch would be a genuinely new K11 Boolean 7-exception atlas under current degree≤5 and cap12, coupled with actual 12-point sections and any four-line. A four-line forces 6≤k≤7 by 170≤216−6k; k=7 leaves at least seven size12 sections and k=6 at least two. Neither the K11 atlas nor its geometric elimination was attempted in this pass.
