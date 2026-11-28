# F17³ size 68: the actual-12-plane branch is impossible

Technical note, 28 November 2026, prepared for independent audit. If a hypothetical spectral pair (X,Y) of cardinality 68 in F17³ has a 12-point affine plane in X, it is impossible. This now covers **all** possible global caps of Y, including ten, eleven and twelve, and does not assume global cap nine from the type-A quotient. With the separately verified both-low and the already audited high cases under both caps eleven, it would exclude size 68. This claims neither completion for an unchecked prior dependency nor a priority claim.

## 1. Inputs and notation

Use STRUCTURE (plane cap 12, line cap four, K≤11), BOOLEAN-K11 (no injective 68-point quotient of cap12 with exactly eleven uniform directions), the independently audited ROOT-K10-RICH / MARKED12 reductions (actual 12-section unique planar type A, opposite injective quotient the unique Type-A Q of planar cap9), and ONE-RICH-EIGHTH (the opposite mate Y has all moments through degree eight equal to zero). Type-A cap9 applies only to the horizontal marked pencil and is never used as a global assumption of this proof. The NEITHER-RICH-PLANAR exact planar direction bounds say that any 10- or 11-point plane section, at line cap4, determines at least ten directions; the cap-four 12-point gate in STRUCTURE gives the same for a 12-section. The complete NEITHER-RICH-K10-ATLAS (all cap-eleven Boolean K10 charts, 45 normalized weights) is reused below without its previous reciprocal pruning, which did not cover the present branch.

For either mate T let U(T) be its uniform projective normals (occupancy four in every level), D(T) its determined directions, q_T(a) the integer variance of an affine-direction occupancy, and w_T(d) the number of unordered determined pairs in direction d. The hypotheses and energy notation are those in NEITHER-RICH-BOTH-LOW:
    D(T) ⊆ U(other),  Σ q_T=19,380,  Σ w_T=2,278,
    Σ q_T²/4 = 17 Σ w_T² + 18,496.
If u=|U(S)|, where S is the opposite mate of T, and k_a=|U(S)∩a^⊥|, the other weighted identity is
    Σ_a k_a q_T(a) = 884u+77,452.                      (1)

**Effective weighted cap ten, on either side.** Whenever q_T(a)>0, a is not in U(T), so a is not a direction of D(S). Projection of S along a is injective. Its line masses are physical plane occupancies, at most 12. Consequently BOOLEAN-K11 makes k_a≤10. A projective line with k_a=11 can exist but its weight q_T(a) is zero. Thus (1) always gives |U(S)|≤131 and each mate has at least 176 nonuniform normals, without any further cap assumption.

For reference write F_j^T(v)=Σ_{t∈T}(v(t))^j for its homogeneous moment of exact order j. Uniform directions always lie on its zero set for 1≤j≤15, regardless of vanishing elsewhere. A nonzero F_j^T has at most j distinct rational line factors, and any pencil with >j points of U(T) is such a factor.

## 2. Cap and second-energy cutoffs

If Y has moments through order nine, all its directional occupancy polynomials have degree≤6: apply power sums to coefficients as in NEITHER-RICH-BOTH-LOW. The standalone degree-six catalogue now gives positive variance in [68,340] at cap12, [68,272] at cap10, and [68,204] at cap9. If it only has M8 and cap≤10, profiles have degree≤7 and positive variance lies in [34,272]. The cap-nine degree≤7 interval [34,204] was exhaustively checked in NEITHER-RICH-BOTH-LOW. The new degree≤6 computation centers each true profile by a translation to kill its coefficient one below the lead, and normalizes the lead through all multiplicative cosets of d-th powers; then it enumerates every lower coefficient. The new true-septic cap10 computation centers its degree-six coefficient and normalizes the lead to 1 (seventh powers bijective), then enumerates the odd part and the feasible even interpolation values as in the cap-nine catalogue. Argument changes preserve q, integer mass and cap. No occupancy 17 can occur here; residues are literal integer entries.

Suppose F_9^X is nonzero. Then at most nine lines of U(X) have k_a≥10. If a normal a of Y has an actual plane with ≥10 points, its at least ten determined directions belong to that pencil of U(X), hence it is one of the at most nine above. In particular, whenever Y has M8, any q_Y>204 requires such a line, because cap9 profiles of degree≤7 have q≤204. Positive k_a>9 on this pencil system are k_a=10, by the effective cap. If q_Y≤C everywhere, (1) gives the upper bound
    |U(X)|≤ floor((9·19,380+9C−77,452)/884).           (2)

To bound D(Y) use at least H nonuniform normals, all positive q between L and C, and at most e exceptional q>204. The pointwise inequality q²≤(L+204)q−204L holds in [L,204]; for q>204 its error is (q−L)(q−204)≤(C−L)(C−204). Therefore
    Σ q_Y² ≤ (L+204)·19,380−204LH+e(C−L)(C−204).     (3)
The energy formula from §1 and Cauchy–Schwarz then give a lower bound on |D(Y)|. This count uses only actual affine plane caps and the projective line factors, not a bound on some projected profile used globally.

## 3. If Y has no section of size 11 or larger

Assume plane cap Y≤10. If it has M9, apply (3) with H=176,L=68,C=272,e=9. This gives |D(Y)|≥123, contradicting |U(X)|≤112 by (2).

Otherwise, because Y has M8 by prior proof, F_9^Y is nonzero and gives the same factor bound on the other uniform set. Use the crude q_X≤512: for mass 68 with cap12, the convexity maximum is five entries of 12, one of 8, others zero, whose squared-distance sum from four is 512. The weighted cap again implies |U(Y)|≤114, using (2) with the mates swapped and C=512. Hence Y has at least 193 nonuniform normals. Equation (3), using H=193,L=34,C=272,e=9, gives |D(Y)|≥106. Set u=|U(X)|; we have 106≤u≤112.

Now strip **all** rational line factors, with their full multiplicities, from F_9^X. If there were m≥6 distinct rational factor lines, the remaining form has degree d≤9−m and no rational line component. A nonconstant such form with a rational zero p has at most 1+18(d−1) rational zeros by counting roots along the 18 lines through p; for d≤1 a residual with no rational line is a nonzero constant (or has degree zero and no roots). Every rational factor line contains at most 11 points of U(X), by the unweighted cap. Thus for m=6,7,8,9 we obtain respectively u≤103,96,88,99. In the m=8 case one factor may repeat, and the constant remainder is correctly allowed. All contradict u≥106. Hence there are at most five distinct factors and at most five q_Y>204. Equation (3) with e=5 raises the lower bound to |D(Y)|≥108.

For u in 108..112 use the nonnegative integer polynomial (k−4)(k−5), which is ≥20 when k≥9. The projective incidence count gives at most g=floor((u²−145u+6,140)/20) lines with k≥9. Of at least 193 nonuniform Y normals, at least 193−g are therefore on k≤8, each spending deficit at least 34 below k=9. At most five nonzero positive-excess normals (k>9) can contribute, each at most 272. Thus necessarily
    884u−96,968 = Σ (k−9)q_Y ≤ 5·272 − 34(193−g).
For u=108,109,110,111,112 the required left sides are −1496,−612,272,1156,2040, while the allowed right sides are −1564,−1462,−1326,−1190,−1054. All fail. This excludes F_9^X≠0 across the entire Y≤10 branch, including those with globally cap nine.

## 4. If Y has a section of size 11 or 12

Let α be the normal of the actual 12-plane in X and β the normal of a chosen ≥11 plane in Y (the normals are vectors in the opposite paired spaces). Project Y along α to the fixed type-A Q_Y. Its line totals are ≤9. If α and β paired to zero, the ≥11 plane in Y would appear as a ≥11 row of Q_Y, impossible. Therefore α and β are not orthogonal.

Project X along β. This projection is injective since β is nonuniform in Y. It has at least ten uniform directions from the chosen high Y section, exactly ten by BOOLEAN-K11. It has no 12-row: such a row would be a physical 12-plane in X with normal α' orthogonal to β, but then Y's injective type-A projection along α' would again put the ≥11 plane in a row of a cap-nine quotient. Thus this X quotient Q_X is among the 45 cap-eleven Boolean K10 grids from the complete atlas, not assumed a priori to be type A.

The two nonorthogonal normals give affine coordinates
    X space = ker α ⊕ span β;  Y space = ker β ⊕ span α.
In these separate quotient bases, the horizontal pairing is invertible, represented by a 2×2 matrix B. The projected marked sections P_X in Q_X and P_Y in Q_Y are affine isomorphic images of their respective sections (axes transverse to their planes); spectrality gives the exact direction equalities
    Bᵀ D(P_X)=U(Q_Y),       B D(P_Y)=U(Q_X).
The inclusions follow from translations being irrelevant to differences, invertibility of the paired kernels, and Fourier uniformity; equality follows because each marked set has ≥10 directions and each target exactly ten. Here U of a planar grid consists of its 1D profile normal vectors, not its line tangent directions. The different normalized quotient bases leave B arbitrary up to nonzero projective scale, hence the exhaustive test uses all 4,896 invertible projective matrices.

The first replay matches every affine Type-A 12-section copy in all 45 Q_X grids by mapping one fixed affine basis to every ordered noncollinear target triple. For every copy and every matrix B compatible with the first equality, invert the second to get a slope mask on Q_Y and enumerate all cliques of size at least eleven in its exact slope graph. Any actual P_Y is among them. Only one Q_X/marked-copy cell survives: cap-eleven atlas index 14 and image-copy index 1 (zero-based in the deterministic replay, not an assumed label from a previous chart). It permits 12 eleven-cliques and one positive 12-clique. This explicitly also covers a second rich-12 mate; no previous both-12 exclusion is needed for this step.

For this fixed surviving Q_X/mark, the second half of the replay forces M9 of Y. The ninth moment of Y vanishes on the horizontal plane because every direction's profile of the known Q_Y is degree≤6; the program directly checks its moments at all 18 normals through order nine. For each j≤9, divide F_j^Y by the vertical direction coordinate and set it to 1, obtaining a bivariate polynomial f of total degree≤8. For every actual outside X site with fixed projected coordinate x in Q_X minus P_X and unknown nonzero depth h_x, the differences to the 12 actual zero-depth points force its vanishing on the patch {(x−p)/h_x:p∈P_X}. All the selected five sites are actual, since the projection is a bijection. Normalize the first depth to 1 by common depth scaling, then exhaust the other four on F17* and Gaussian-eliminate the degree≤8 evaluations. A full-rank prefix cannot admit a nonzero f and need not branch. Exactly 25,025 prefixes, no surviving full depth choice, establish the entire ninth vanishing of Y. This is a necessary cross-patch check on X alone, not a test of a joint arbitrary-height sequence or an assumption that the selected P_Y has size12.

Now use (3) with H=176,L=68,C=340,e=9: the true global Y cap may be 11 or 12, and its newly forced M9 gives that exact cap12 variance bound. It implies |D(Y)|≥115; (2) gives |U(X)|≤113. Thus F_9^X≠0 fails in this remaining branch also.

## 5. The rich fibre determinant

Sections 3 and 4 together give F_9^X identically zero, and their proof applies after **every translation** of X: chart types, uniformity, caps, and the assumed Y moments are unaffected. For any nonzero direction v and every c∈F17, translate X by a vector x₀ with v(x₀)=c. Then Σ_X(v(x)+c)^9=0; interpolation in c (degree≤9) and nonzero binomial coefficients give every directional moment of degree≤9. Therefore every ordinary mixed moment of X through degree nine vanishes. No lower-order moment of X was silently needed to close the ninth form.

Use coordinates (x,y,z) with z=0 the actual 12-plane, and its in-plane coordinates giving the literal Type-A section (affine planar gauges are extendable to the ambient space). Its affine evaluation ranks through degrees 0,…,5 are (1,3,6,9,11,12), checked by the arithmetic replay. The exhibited 12 polynomial basis elements b_i are monomials of degrees e_i with total Σe_i=30. Their square 12×12 evaluation matrix E on the marked plane is invertible.

Define the entries of a polynomial matrix M(z) by unique reduced interpolation of their values at all t∈F17:
    M_i,j(t)=Σ_{(x,y,t)∈X} b_i(x,y)b_j(x,y).
Since X has vanishing moments through degree nine, Σ_t t^h M_i,j(t)=0 for 0≤h≤9−e_i−e_j. The same power-sum coefficient formula gives deg M_i,j≤6+e_i+e_j. For e_i+e_j=10 there is no moment to use, but every reduced interpolation has degree≤16, which is exactly the claimed bound. Consequently deg det M≤12·6+2Σe_i=132. Yet M(0)=EᵀE is invertible over F17, so det M is not the zero polynomial.

At every t, M(t) is the Gram of an n_t×12 evaluation matrix, where n_t=|X∩{z=t}|≤12, and hence its rank is ≤n_t. A constant invertible row operation can make at least 12−n_t rows of M(t) zero; each such polynomial row is componentwise divisible by z−t. Thus det M has multiplicity at least 12−n_t at each t. Summing gives degree at least 17·12−68=136, contradicting 132. No algebraic curve, smoothness, flatness or nonsingularity at any other level is assumed.

## Replay and scope

* ACTUAL12-NINTH-ENERGY.cjs: independent local profiles, the exact type-A basis, energy inequalities and residual arithmetic. Copy to .cjs and compare stdout with ACTUAL12-NINTH-ENERGY-EXPECTED.jsonl.
* ACTUAL12-NINTH-RECIPROCAL.cjs: direct all-grid fixture check, affine copy census, high-section dual pairing and 25,025-prefix signed-depth algebra. Copy to .cjs; pass the regenerated NEITHER-RICH-K10-ATLAS-EXPECTED.jsonl output as its sole filename argument. Compare stdout with ACTUAL12-NINTH-RECIPROCAL-EXPECTED.jsonl. The 45-chart input itself has a prior complete exact search; this checker does not claim to regenerate it.
* Together the two replays support the actual-12-plane exclusion. This branch is separate from NEITHER-RICH-BOTH-LOW and from the earlier no-12 high-sector proofs. Publication and independent audit have not been performed by this worker.

Primary context: [Fallon–Mayeli–Villano](https://arxiv.org/html/1902.02936) for the general prime-grid direction and cap framework; [Ferguson–Iosevich, §11](https://arxiv.org/html/2610.30712v1#S11) for size 44 in F11³, and [Malikiosis](https://link.springer.com/article/10.1007/s43670-023-00078-2) for the projective Fourier-weight approach. None of these is being cited as a substitute for the exact F17 arguments above.
