# F17 size 68: no weighted K11 pencil at plane cap nine

Technical note, 28 November 2026. A 68-point set \(Y\subset F17³\) of affine plane cap at most nine cannot have a projective pencil with exactly eleven uniform normals (normal uniform means all 17 affine levels of that normal have size four). The theorem holds for any set with this plane cap, with or without a spectral mate or moment conditions. In the size-68 spectral problem STRUCTURE already excludes \(K\ge12\), so the low mate in any one-high pair has \(K(Y)\le10\), and both low mates in a both-low pair have \(K\le10\). In particular, combined with NEITHER-RICH-ONE-HIGH-NORMAL, every projective line meets \(D(X)\) of the high mate in **between four and ten** directions. This is not an exclusion of one-high or both-low size 68.

## Weighted setup and exact local catalogue

Project \(Y\) along the annihilator of a hypothetical \(K=11\) pencil. Fibre weights \(w(x,y)\) are nonnegative integers, not assumed Boolean. Choose projective coordinates in the quotient so that infinity is regular and the seven nonuniform slopes \(s_i\) are finite. Write their level profiles \(g_i\) as polynomials of least residues in F17; their actual integer values are already in \(0,\ldots,9\). The exact weighted Radon identity is
    sum_i g_i(y−s_i x) = 24+17w(x,y).
Reducing modulo 17, the homogeneous components give \(\sum_i c_{ij}s_i^h=0\) for \(0\le h\le j\), where \(c_{ij}\) is the degree-j coefficient of \(g_i\). The binomial coefficients are invertible for \(0\le j\le16\), so any highest \(j\ge6\) would give full column rank on the seven slopes. Hence every profile has degree at most five. In degree \(j\le5\) the exact nullspace consists of \(c_{ij}=\lambda_i R_j(s_i)\) for \(\deg R_j\le5-j\), with \(\lambda_i=(\prod_{r\ne i}(s_i-s_r))^{-1}\). The weight identity \(\sum \lambda_i s_i^h=0\) for \(h\le5\) follows by extracting degree six in interpolation, and the matching dimension gives the whole nullspace.

A nonuniform profile cannot have constant residue since its integer values are in \(0,\ldots,9\). A translation of its argument centers any degree \(d=1,\ldots,5\) by killing its \(d-1\) coefficient (for \(d=1\), centering the constant; this does not affect mass/cap). The standalone exact catalogue enumerates all 16 possible nonzero leads and all remaining centered coefficients, tests all 17 integer levels for cap and mass 68, and records variance \(q=\sum_t(g_i(t)-4)^2\). Across all leads it finds:
    degree ≤3: 0;
    degree 4: 12, all q=136;
    degree 5: 64, 32 each of q=102 and 136.
The 4 quintics per possible lead are used explicitly; the quartic list is independently translated back and coefficient evaluations checked.

The exact variance identity for the weighted projection is 
    sum_i q(g_i) = 17 sum_(x,y) w(x,y)^2 − 272.
Indeed the 18 uncentered squared norms sum to \(17\sum w^2+68^2\), by counting ordered pairs at a common projection level, and centering subtracts \(18\cdot 17\cdot16\). The mean/variance contribution from regular profiles is zero. From the local maxima and \(\sum w=68\) we obtain \(68\le\sum w^2\le72\), with an even excess over 68 because each \(w^2-w\) is even. Thus the allowed sums are exactly 884,918,952 as a necessary test. These include zero, one or two sites of weight two; there is no assumption that the projection is injective.

## Complete simultaneously normalized search

The code enumerates projective orbits of the \(18\choose7\)=31,824 exceptional masks using all 4,896 first-nonzero-normalized invertible projective matrices. There are ten exact orbits. In each take a representative and move a regular slope to infinity. Label its seven exceptional slopes in the resulting linear chart; no permutation of independently already fixed coefficient values is assumed.

* **Quintic top:** \(R_5\) is nonzero constant, so every profile is quintic. A common scalar coordinate dilation makes \(R_5=1\) because fifth powers permute F17 units. A common translation of both plane coordinates changes \(R_4\) by \(5R_5\) times an arbitrary affine function of slope, and so centers all seven profiles simultaneously. The exact four centered quintics at each now prescribed lead give \(4^7=16,384\) choices in each orbit. Exactly 3,712 in each orbit pass the complete variance test. Zero pass the exact positive-degree homogeneous coefficient identities.
* **Quartic top:** all profiles are quartic, and \(R_4\) is affine and nonzero at each of the seven labels. Enumerate all such affine polynomials, not merely nonzero constants. Translating plane coordinates adds \(4 R_4(s)\) times an arbitrary affine function of \(s\) to \(R_3(s)\). If \(R_4\) is constant, use it to leave \(R_3(s)=c s^2\). If \(R_4\) is nonconstant, divide \(R_3\) by \(R_4\) and remove the affine quotient, leaving constant remainder \(c\). In either case enumerate all 17 possible \(c\). For each lead \(c_{i4}\) and prescribed \(c_{i3}\), there is a unique local argument translation of a centered quartic, with phase \(c_{i3}/(4c_{i4})\). Enumerate every centered choice with that lead and this phase. Four mask orbits have any variance-consistent tuple, with counts 544,2,176,544,544. Zero satisfy all homogeneous coefficient identities.

The intersection of the two necessary tests is empty, so no full grid must be reconstructed to prove exclusion (the replay contains the remaining exact integer Radon calculation if a candidate were ever present). The previous [private BOOLEAN-K11] computation was the injective case and used larger cap; the present result is a different weighted statement, including all double-site options.

## Replay and scope

Copy WEIGHTED-K11-CAP9.cjs to .cjs and run Node; compare the exact single-line expected JSON. The source starts from the known general PGL canonicalization but independently regenerates the cap-nine local counts and explicitly handles the quartic affine-weight branch; no random branch, cutoff, or assumption on spectral chart type. No external action or priority claim.