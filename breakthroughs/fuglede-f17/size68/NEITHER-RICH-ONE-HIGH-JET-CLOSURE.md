# F17 size 68: exclusion of the exactly-one-high branch by framed fibre jets

In a hypothetical size-68 spectral pair \((X,Y)\) in F17³, suppose both affine plane caps are at most eleven and exactly one mate \(X\) has a 10- or 11-point affine plane. This is **impossible**. The argument uses the actual degree-ten horizontal moment obstruction on the low mate's marked quotient and the exact Gram ideal filtration at the high mate. It does not assume the ninth or tenth moments vanish on \(Y\), and it keeps all allowed mixed terms of the filtered product. Combined with the separately audited both-high exclusions, any remaining hypothetical pair with both caps at most eleven must have **both plane caps at most nine**. The separate actual 12-point-plane and both-low branches are handled elsewhere in the size-68 proof.

## 1. Inherited exact reductions and the actual directional form

Use [the first one-high moment proof](NEITHER-RICH-ONE-HIGH.md), [its Q15 continuation](NEITHER-RICH-ONE-HIGH-Q15-M9.md), and [Gram saturation](NEITHER-RICH-ONE-HIGH-GRAM.md). In the exactly-one-high situation the low mate \(Y\) is an injective graph over a Boolean quotient Q14 or Q15 along the chosen high normal. Both types give all mixed moments of \(X\) through nine. The Gram argument rules out 11-planes, producing an actual saturated 10-point plane of \(X\), a finite free filtered affine height algebra \(B\) of rank ten and a unique irreducible cubic \(S\) vanishing on that algebra's affine curve. No global irreducibility or smoothness of the curve is needed; at the marked split reduced fibre there are ten formal branches. The irreducibility needed below is only that of \(S\) as a polynomial over \(\mathbb F_{17}\).

Take the saturated plane as affine \(z=0\) (translate its level), and write its actual ten sites as
    P_i=(p_i,0),   p_i=(x_i,y_i),  i=1,…,10.
The curve projection along \(z\) is finite flat of degree ten and the fibre at \(z=0\) is these ten distinct, rational, reduced sites. The planar evaluation ranks through degree four are \((1,3,6,9,10)\). Both facts are parts of the audited Gram saturation.

Let \(F(d)=\sum_{y\in Y}(y\cdot d)^{10}\) be the actual directional moment. For every direction of \(D(X)\), \(Y\)'s histogram has four sites at each of 17 field levels, so \(F=0\) there since \(\sum_{t\in F17}t^{10}=0\). The horizontal binary restriction
    \(\Phi(w)=F(w,0)\), \(w=(u,v)\),
is nonzero in both quotient types, checked directly on the literal Boolean coordinates (no knowledge of the unknown heights in \(Y\) is used). In those literal quotient-dual charts, the roots in the convention \([u:v]=[1:s]\) are respectively
    Q14: 0,7,8,9,10,11,12,13,14,16;
    Q15: 0,5,6,7,8,9,10,12,14,15.
These roots are simple, since a nonzero degree-ten binary form has these ten distinct roots. Independently \(P\) has exactly ten determined directions by the prior high-plane planar direction gate and the \(K=10\) marked quotient. Its directions are therefore exactly the root palette of \(\Phi\).

For the finite computation one may place \(P\) in the corresponding established normalized marked palette with vertical missing, and use \(\Phi(u,v)=\prod_s(v-s u)\) over the ten allowed finite slopes. The exact replay checks the projective orbit transfer from the literal horizontal roots, and tests all normalized planar shape domains for that palette. An invertible coordinate change of the high plane can be extended to the affine space, with the contragredient change on \(Y\) and homogeneous form; \(\Phi\) is determined up to a nonzero scalar by the transferred roots. Scaling the actual annihilator form by that scalar is harmless. All later affine normalizations preserve its horizontal root data.

## 2. A filtered ideal basis over the height variable, not just the two global ideal generators

Let \(B\) be the affine coordinate ring of \(C\), with degree filtration \(B_{\le d}\), and \(I\) the ideal in \(B\) of functions vanishing on the actual set \(X\). Choose the degree-adapted greedy monomial basis \(b_k(x,y)\) on \(P\) (any additive degree-compatible order). Its degrees \(e_k\), in order, are
    0,1,1,2,2,2,3,3,3,4.
The earlier Gram saturation proves \(B\) is free over F17[z] on these same ten labels and, more precisely, degree-\(\le d\) coordinates \(c(z)\) satisfy \(\deg c_k\le d-e_k\). This assertion is from its filtered multiplication/Cramer argument, not from an assumption that each actual fibre is reduced.

For the symmetric Gram polynomial \(M(z)\) of that prior argument, each entry has bound \(\deg M_{ik}\le6+e_i+e_k\), and \(M(t)=E(t)^{\mathsf T}E(t)\) on the actual points of \(X\) at each rational level \(t\). The matrix \(E(t)\) always has full row rank on its actual marks; only at \(0\) are ten such rows needed here. For \(c(z)\) representing any \(h\in I\cap B_{\le d}\), \(M(z)c(z)\) is divisible by \(P_0(z)=z^{17}-z\). Hence the assignment
    \(h\mapsto M(z)c(z)/P_0(z)\)
is an injective linear map into columns satisfying \(\deg_k\le d+e_k-11\). The exact Hilbert functions of \(C\) and \(X\) in GRAM make this an **isomorphism in each degree bound \(d\le10\)**: the target dimensions are \((0,0,0,0,0,0,0,1,5,12,21)\) for \(d=0,\ldots,10\), equal to the known kernel dimensions. Negative degree means a zero entry.

Consequently for every \(k\) with \(e_k\ge1\) there is an actual element \(n_k\in I\) of degree at most \(r_k=11-e_k\) mapping to the coordinate vector \(\mathbf e_k\). For every \(d\le10\), every actual \(I\)-factor of degree at most \(d\) has a unique expansion \(\sum_k n_k a_k(z)\) with \(\deg a_k\le d-r_k\). This explicitly allows products that depend on both variables of a kernel, by keeping the allowed powers of the left height variable. It is stronger for the present purpose than simply quoting two generators of the curve's canonical module.

## 3. Evaluation along all ten formal branches of the saturated fibre

Let \(\mathbf u,\mathbf v\) denote points on two copies of the affine curve. The image of
    \(G(\mathbf u,\mathbf v)=F(\mathbf u-\mathbf v)\)
in \(B\otimes B\) has total filtered degree at most ten and is zero on \(X\times X\). The filtered kernel of evaluation there is generated by terms containing an \(I\) factor. To justify the filtration, take bases compatible with both \(I\cap B_{\le d}\) and the filtration of \(B\); their tensor products identify the kernel and degrees term by term. This is the exact argument of RECIPROCAL8, here at degree ten. On fixing the right point \(\mathbf v=P_j\in X\), all right-\(I\) terms vanish, while by §2 the full left-\(I\) part has the form
    \(G(\mathbf u,P_j)=\sum_k n_k(\mathbf u)\,A_k(z_{\mathbf u},P_j)\)
with \(A_k\) a polynomial in the left height and right coordinates of total degree at most \(10-r_k=e_k-1\). This is not a claim that an \(I\) generator's mixed coefficients depend only on the other variable; the permitted dependence on the left height is essential. It includes all terms of the original suitable filtered representation. The label with \(e_k=0\) has no such term.

The completed local height base is F17[[t]]. Since the finite-flat fibre at zero splits as ten rational reduced points, it is étale at each, and each marked branch has unique formal coordinates \(\mathbf u_i(t)=(p_i(t),t)\) with \(p_i(0)=p_i\). Let \(E_*(t)\) be the ten-by-ten matrix of the \(b_k\) evaluated at those formal branches. \(E_*(0)=E_0\) is invertible (which is exactly the marked planar basis above). The vector of \(n_k\) on those branches is
    \(P_0(t)\,E_*(t) M(t)^{-1} \mathbf e_k\).
Here \(M(t)\) is invertible as a formal matrix near zero because \(M(0)=E_0^{\mathsf T}E_0\). Thus the matrix of these vectors divided by \(t\), augmented by the unused \(e_k=0\) formal column with coefficient zero, has invertible constant term
    \( -E_0 M(0)^{-1}=-(E_0^{\mathsf T})^{-1}.\)
No assumption is made that the formal \(E_*(t)\) itself consists of actual marked points at every level. The formula follows from the actual polynomial columns for \(n_k\), not a claim about the Gram at nonrational heights.

Suppose for a positive \(r\) the Taylor coefficients of \(G(\mathbf u_i(t),P_j)\) of orders \(<r\) are all zero, for all \(i,j\). The displayed invertibility then forces each scalar polynomial \(A_k(t,P_j)\) divisible by \(t^{r-1}\); this conclusion uses all ten branch rows simultaneously. The \(r\)-th coefficient matrix of \(G\) therefore belongs to the following exact computable space:
    \(\mathcal U_r=\operatorname{span}\{ d_k(i)\,b(p_j): e_k\ge r,\ \deg b\le e_k-r\},\)
where \(d_k\) is the \(k\)-th column of \((E_0^{\mathsf T})^{-1}\) and \(b\) ranges over planar monomials. A common minus sign is absorbed into the span. This implication is all that is needed; no sufficiency interpretation for those matrices is made.

## 4. Three exact jet checks

Expand the homogeneous \(F\) as
    \(F(w,z)=\Phi(w)+\sum_{r=1}^{10} z^r\Psi_{10-r}(w)\)
with binary \(\Psi\) homogeneous at each indicated degree. Write \(a_{i,r}\in F17²\) for the coefficient of \(t^r\) in \(p_i(t)-p_i\). If all lower positive orders \(a_{i,k},\Psi_{10-k}\) are zero for \(k<r\), then the first potentially nonzero coefficient of \(G(\mathbf u_i(t),P_j)\) is
    \(J_{ij}^{(r)}=\nabla\Phi(p_i-p_j)\cdot a_{i,r}+\Psi_{10-r}(p_i-p_j).\)
Its order-zero term is zero since all marked pair differences are roots of \(\Phi\). This formula is exact in F17[[t]] at the first potential order; all nonlinear horizontal displacement terms have order at least \(2r>r\). An actual lift must have \(J^{(r)}\in\mathcal U_r\).

For a fixed marked shape this is an ordinary finite-field linear system on 20 branch tangent coefficients at order \(r\) and \(11-r\) coefficients of \(\Psi_{10-r}\), modulo the displayed \(\mathcal U_r\) columns. The executable enumerates all marked planar shapes by the earlier cap-four atlas algorithm: choose the normalized 10-abscissa set up to field affine transformations (use the same scale on ordinate to preserve the allowed slopes), fix its first ordinate by translation, use the exact ten-slope height recursion, and keep cubic evaluation rank nine, as required. It constructs the actual E inverse from those literal points. Across all 43 Q14 and all 24 Q15 normalized rank-nine shapes, the exact results are:

    order r                       1     2     3
    dim allowed U_r               38    18     6
    projected solution dimension   2     0     0

Projection here means the freedom in the 20 branch jets and \(11-r\) binary coefficients, with the nuisance \(\mathcal U_r\) coefficients eliminated via exact rank difference. It does not use that the actual \(F\) came from a moment rather than any candidate directional form with this \(\Phi\). At order one the two-dimensional solution space consists exactly of the two common shears: for fixed \(a\in F17²\), choose \(a_{i,1}=a\) for every \(i\) and \(\Psi_9=-\nabla\Phi\cdot a\). These are two independent solutions since their common \(a\) values are independent. Apply the allowed affine shear \(w'=w-a z\). The new branch coefficients have \(a'_{i,1}=0\), and the transformed form \(F'(w',z)=F(w'+az,z)\) has \(\Psi'_9=0\). The high plane P, its normalized shapes, and its monomial basis values \(E_0\) are unchanged. Multiplication and the affine total filtration are invariant under this shear; one can recompute its valid Gram columns in the new coordinates.

Now the order-two implication holds and forces \(a_{i,2},\Psi_8\) all zero. Induction to order three then forces the corresponding \(a_{i,3},\Psi_7\) all zero as well. Thus all ten actual formal branches are vertically stationary in their horizontal coordinates through cubic order.

## 5. The four-point line contradiction

In the sheared physical coordinates write the known unique cubic surface equation as
    \(S(w,z)=S_0(w)+z S_1(w)+z^2 S_2(w)+z^3 S_3\),
with horizontal coefficient degrees at most 3,2,1,0 respectively. It vanishes identically along every formal branch of \(C\). Since \(p_i(t)=p_i+O(t^4)\), reducing this identity modulo \(t^4\) gives \(S_j(p_i)=0\) for every \(i\) and \(j=1,2,3\). There is no nonzero affine quadratic relation on the ten marked planar sites (quadratic evaluation rank six), hence each of those three lower-degree coefficient polynomials is identically zero. Thus \(S\) is independent of \(z\). The independent marked-fibre replay finds at least one actual four-point line in every shape. On that affine line, the restriction of the cubic S₀ has four distinct roots, so it vanishes identically on the line. Therefore its affine-linear defining polynomial divides S₀ over F17, and also divides S because S=S₀ does not involve z. The cubic is irreducible, a contradiction. This excludes the one-high spectral pair without any cone classification.

Run NEITHER-RICH-ONE-HIGH-JET-CLOSURE.cjs with Node.js and compare the exact one-line NEITHER-RICH-ONE-HIGH-JET-CLOSURE-EXPECTED.jsonl. The replay rebuilds the two finite normalized shape cells, checks the marked root palette orbit directly from the fixed quotient sites, and tests exact first, second and third linear jet constraints. No numerical search, cutoff, M9 on the low mate, or discarded two-variable mixed coefficient is involved. The companion `JET-INDEPENDENT.cjs` independently regenerates the exact rank data and checks physical four-point lines for all 43 Q14 and 24 Q15 shapes. Its output is `JET-INDEPENDENT-EXPECTED.json`.