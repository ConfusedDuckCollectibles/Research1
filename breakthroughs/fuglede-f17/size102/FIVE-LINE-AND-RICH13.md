# Size 102 over F17 cubed: no five-line and no 13-plane

Private exact continuation. **Conclusion:** every member of any hypothetical 102-point spectral pair has affine line cap4 and affine plane cap12. In particular every previously unresolved 13-point reciprocal K12 branch is excluded. This does not rule out size102. It does not yet rule out a weighted/noninjective K12 pencil under cap12.

Dependencies are STRUCTURE.md (D of either member is contained in the mate's uniform direction set, cap13, every uniform pencil at most12, Boolean K12 atlas), SIX-LINE.md (line cap5 and noncollinear six-point minimum six directions), MOMENT10.md (uniform-pencil lower6 and all mixed moments through total degree10), and RICH13-RECIPROCITY.md (complete planar catalogue and groups A/B/C fixed point). See [Fallon–Mayeli–Villano](https://arxiv.org/html/1902.02936), and [Ferguson–Iosevich §§11–13](https://arxiv.org/html/2610.30712v1#S13) for related published direction and moment methods. This new deduction is specific to the bounded-field marked sections, not a general extrapolation.

## 1. A five-line marks thirteen-point sections which cannot induce K12

Let E contain a five-point affine line ℓ with projective direction v. Planes through ℓ have total occupancy 102+17·5=187. If k of their projective normals in v^⊥ are uniform, 187≤6k+13(18−k) implies k≤6; six-blocking gives k=6. Each uniform plane contains ℓ's five points plus one point outside ℓ. The twelve nonuniform planes carry total151 and are individually at most13, so at least seven are 13-planes. These are distinct affine planes and normals through ℓ.

Every parallel section of A with normal v has six points, because v lies in D(E). Its tangent secants belong to the same six uniform directions of E in v^⊥. It is noncollinear (line cap5) and therefore determines at least six directions, so all 17 sections determine **exactly the same six directions**.

Consider any actual 13-point plane P of E containing ℓ, at normal α. Its nonuniformity makes α absent from D(A); Q=π_α A is injective. Suppose its pencil has K12. The direction v, in P's tangent plane, is a marked regular family of Q. The same 17 v-slices of A, when projected along α, give all 17 six-point Q rows at this one family. In any fixed chart taking α as the vertical missing direction in the A slice planes, they must lift over their abscissa sets to a **common** six-direction finite slope palette.

The mechanism for the exact test is as follows. Identify v with the slope label of the normal functional in Q, in the same pairing-adapted convention as RICH13-RECIPROCITY.md. The regular row's standard abscissa is a linear coordinate on its quotient line; its pullback has the same kernel and direction scale on all parallel A slice planes. Independent row shifts and common rescalings of its two coordinates can normalize each abscissa domain without changing slopes. A global height scale/shear takes the common palette to one AGL six-subset representative while preserving the domain. Thus we need not choose any row heights jointly: **a single palette must admit each one of the 17 row-domain orbits individually**. This is a necessary relaxation only.

FIVE-LINE-MARKS.cjs enumerates all 49 AGL domain reps and all 49 AGL finite six-slope palette reps; MRV exhausts every height function fixing the first height to zero. It retains exact six-direction models only (which automatically are noncollinear and cap5). There are 383 occupied palette/domain cells, 619 heights. Test every chart/marked regular direction of all 12 cap13 grids. Group A has exactly one possible marked direction per raw normalized model (12,10,10,12), Group B none, and Group C one but was already excluded by prior rich reciprocity. In the 4 surviving precursor shapes per Group A raw model, **none** has a five-line in the corresponding possible direction. The exact marked-palette test and the old fixed point therefore exclude *every* K12 shadow induced by a 13-plane containing a five-line. The premise does not require every 13-plane of a hypothetical pair to have a five-line.

It also excludes Group A outright: every one of its four surviving precursor shapes at every raw model contains a five-line. Group C was previously gone. Thus every possible 13-plane inducing K12 is in Group B, with a precursor among ten line-cap4 13-point shapes per raw model. Their full 12 direction count is checked. For such a B chart, its unique rich mate normal β has two size13 sections, each with marked abscissa AGL mask 8191. However the actual driving plane P projects along β into only masks 14335,16127,24063,24573,26623, never 8191. If either of those mate 13-planes had no five-line, the planar catalogue would give it 12 directions (every ten-direction shape has a five-line; eleven is not attained). Its reciprocal E quotient would have K12, and would therefore have to be Group B again. The induced marked row at α would have to have mask 8191, contradicting the actual projected domain of P. Consequently a Group B 13-induced K12 chart forces a five-line in **each** of those two actual mate 13-planes. This reciprocal conditional does not assume any uniqueness of the plane's 3D lift.

## 2. Marked radial words at a five-line

All ≥7 size13 planes through any five-line must now have their mate shadow K≤11, by §1. So their own determined directions are ≤11. The complete 13-point planar catalogue has only exactly10 or12 directions under cap5, hence these are all ten-direction shapes. Project E along v onto a 2D quotient and write its integer fiber weights w. Translate so the five-line collapses to the origin. The parallel-to-ℓ affine fibers inside one marked plane give the radial weight word w(t d) indexed by t∈F17 for its projective direction d through the quotient origin.

For each ten-direction shape and each of its actual five-lines, the same replay records the five-set on that line up to affine equivalence and its radial weight word up to t→a t, fixing t=0. There are exactly the following 22 marked occurrences in the normalized shapes:

| five-set orbit bitmask | radial word | occurrences |
|---|---|---:|
| 31 | 50000022002200000 | 2 |
| 93 | 50000201111020000 | 8 |
| 313 | 50100011111100010 | 8 |
| 313 | 50000022002200000 | 4 |

The fixed actual five-point line has the same first-column orbit in every radial section, although it can move between the two possible words for orbit313. Every word is centrally symmetric in the transverse coordinate; its odd radial moments vanish. The first/non-93 and third words each have radial tenth moment zero. The orbit93 word has moments S10=15 and S8=13 in F17, scaled by a^10 or a^8 respectively after dilating the word. These assertions are evaluated entirely modulo17.

## 3. Mixed moments force homogeneous binary parts

W(x,y) is the reduced polynomial over F17 equal to w(x,y) modulo17, of degree≤16 individually in x,y. All weighted mixed moments of w of total degree≤10 vanish by projecting the actual E collection and using MOMENT10.md; affine origin shifts are allowed because all lower moments vanish too. For every monomial x^i y^j with i+j≥22, pair it with x^(16−i)y^(16−j). The latter has total≤10; the power sum of each variable over F17 is zero except at exponent16 in the range in use, where it is −1. Thus this mixed moment equals exactly the coefficient of x^i y^j in W. All degrees≥22 vanish, so W has total degree≤21.

For any nonzero vector u, let S_k(u)=Σ_(t∈F17) w(tu)t^k. For k∈{7,8,9,10}, this is the negative of the homogeneous component W_(16−k) evaluated at u: only exponent16 survives, since in these ranges k+21≤31. In particular S10,S9,S8,S7 are respectively homogeneous forms of degrees6,7,8,9. At each of the six uniform rays, w(0)=5 and there is exactly one nonzero site a_s u_s of weight1, so S_k(u_s)=a_s^k, nonzero.

The ≥7 rich rays of §2 are zeros of the binary degree-7 form S9. It is nonzero on the six uniform rays. Thus there are exactly seven rich rays, with label set R, and S9 is a nonzero scalar times the product Z_R(u)=∏_(r∈R)det(u,u_r) for fixed projective representatives u_r. The latter form has exactly the indicated root factors. Since all directions under consideration are on the quotient projective line, this is ordinary binary factorization, not a claim about global zero-set components.

For orbit31 or313, S10 would vanish on all seven rich rays; degree6 then forces S10 identically zero, contradicting the six uniform values. Thus the common fixed five-set must be orbit93, and all seven rich words uniformly have its unique type, up to dilation along the ray.

Apply a global nonzero scalar dilation in the quotient to normalize S9=Z_R (the ninth-power map is bijective on F17×). Every uniform offpoint is then a_s=Z_R(u_s)^9, since 9·9≡1 mod16. The seven rich rays also kill S7; its degree9 implies S7=Z_R·q_2. On the uniform rays,
  q_2(u_s)=a_s^7/a_s^9=a_s^(−2)=Z_R(u_s)^(−2).
Thus we can test all possible pairs S (six uniform), R (seven rich), disjoint. Up to PGL(2,17), S has ten exact orbits on 18 labels. Fix each representative, and exhaust every R among the other twelve labels. The S9 normalization is performed in these coordinates after choosing the representative, so no assumption that affine scaling moves the mask is made. Represent finite s by (1,s) and infinity by (0,1); these are consistently used in all determinant values and binary polynomial evaluations.

FIVE-LINE-EVEN.cjs enumerates all 7,920 masks and exact fits q_2 at the six uniform labels. Forty remain, in four S orbits (8,8,8,16). Now S10 is a homogeneous sextic whose six known uniform values are a_s^10. Evaluations at six distinct projective points have rank6 on binary degree6 forms; exact Gaussian elimination leaves one free scalar. For each of its 17 choices, each of the seven rich S10 values must equal 15·λ_r^10 for λ_r∈F17×. This determines λ_r up to sign (kernel of x→x^10 is {±1}), and hence fixes S8(u_r)=13·λ_r^8 uniquely. There are 42 choices consistent so far. Along with the six uniform eighth moments a_s^8, these give 13 prescribed values of the binary octic S8. **None of the 42 fits a binary degree-8 form.** Exact Gaussian elimination includes infinity and checks consistency; no coefficient approximation, random case or cutoff enters this gate. This is the contradiction to every possible five-line.

## 4. Plane cap and replay

Both mates now have line cap4. Any remaining 13-plane determines 12 directions by the 13-point atlas: no ≤9, at most12 by the uniform-pencil cap, no exactly11, and all exactly10 shapes have a five-line. Its opposite Boolean quotient must have K12. By §1 only Group B is allowed, and it forces five-lines in that mate. This is impossible. The plane cap is therefore12 in both members. In particular all cap13-admissible Boolean K12 models disappear from actual injective projections because every one had a size13 row. Weighted K12 without injectivity, and K10/K11, require separate work.

To replay, strip Markdown fences from the old RICH13-RECIPROCITY-INDEPENDENT.js and the new FIVE-LINE-MARKS.cjs, FIVE-LINE-EVEN.cjs. Run:
  node FIVE-LINE-MARKS.cjs RICH13-RECIPROCITY-INDEPENDENT.js
  node FIVE-LINE-EVEN.cjs
Compare the corresponding expected JSON files. The first checker independently generates the marked six-point catalogue, recomputes the old geometric fixed-point input with the saved script, and checks the new regular-palette and marked word gates. The second is standalone and contains the full exact root-to-no-octic calculation, including the 42 surviving sextic controls. Node is a convenience; both sources were also run in V8. This is a private checked step, not a publication or a complete size102 exclusion.
