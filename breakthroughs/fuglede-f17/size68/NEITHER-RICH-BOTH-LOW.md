# F17³, size 68: the both-plane-cap-nine branch is impossible

Technical note, 28 November 2026. No spectral pair of size 68 in F17³ can have both members of affine plane cap at most nine. Combined with the previously established exactly-one-high and simultaneous-high exclusions for plane caps at most eleven, this closes **the entire neither-12-plane branch**. An actual 12-point plane is a different branch and is not excluded here. This proof does not use the high cubic curve, its jet argument, or the auxiliary weighted K10 atlas.

## 1. Inputs and notation

Let (X,Y) be a hypothetical size-68 spectral pair in paired three-dimensional F17 spaces. Write D(X) for its projective difference directions in the X space and U(X) for its uniform normals in the Y space: all 17 affine levels have four points. Then D(X)⊆U(Y) and D(Y)⊆U(X), by character orthogonality. A projective line is a pencil. The previous STRUCTURE and WEIGHTED-K11-CAP9 gates imply that every pencil contains at most ten points of either U, and each physical line in either member contains at most four points. The previous NEITHER-RICH-MOMENTS gate implies both mates have all moments through degree seven equal to zero; moreover, if D(X) has a pencil with at most three directions then the eighth moments of Y all vanish. The arguments for these inputs assumed plane cap at most eleven and apply here.

For a normal a, let g_X(a,t) be its integer occupancy at the field level t, and q_X(a)=Σ_t(g_X(a,t)−4)². This is independent of representative of a, and is zero exactly on U(X). For a projective direction d of X, let w_X(d) count unordered pairs in X with direction d, including weight zero if not determined. There are C(68,2)=2,278 pairs.

## 2. Two exact quadratic energy counts

In the projective duality use ℓ_a={d: a(d)=0}, the line of directions in the physical X plane with normal a. Its sum of weights W_a=Σ_{d∈ℓ_a}w_X(d) is Σ_t C(g_X(a,t),2), hence q_X(a)=2(W_a−102). Every direction point is on 18 projective lines, and every distinct pair of direction points is on exactly one. Thus

    Σ_a q_X(a) = 19,380,
    Σ_a q_X(a)²/4 = 17 Σ_d w_X(d)² + 18,496.

For the second identity, Σ_a W_a²=17Σ_d w_X(d)²+2,278² and Σ_a W_a=18·2,278; expand Σ_a(W_a−102)². It follows from Cauchy–Schwarz that |D(X)| ≥ 2,278²/Σ_d w_X(d)².

A second use of the same design gives Σ_{a:ℓ_a∋d} q_X(a)=884+34w_X(d). In fact summing W_a over the 18 lines through d counts w_X(d) 18 times and every other direction once, then subtracts 18·102 and multiplies by two. In particular, taking S=U(Y), u=|S|, k_a=|S∩ℓ_a| and summing in the other order gives

    Σ_a k_a q_X(a) = 884u + 77,452.                       (1)

Here one uses D(X)⊆S, so Σ_{d∈S} w_X(d)=2,278. Since every k_a ≤10, (1) gives u≤131, for either mate.

If all positive q_X are in [L,C] and there are at least H nonuniform normals, then each positive q satisfies q²≤(L+C)q−LC. Sum over the nonuniform normals to get

    Σ_a q_X(a)² ≤ (L+C)·19,380 − LC H,
    |D(X)| ≥ ceil(2,278² / floor(((L+C)·19,380−LC H−73,984)/68)).   (2)

All uses of (2) have a positive denominator.

## 3. Exact one-dimensional variance bounds

For a physical occupancy g in 0..9 its integer entries are the unique least residues of its reduced F17 polynomial. If moments through degree j vanish, its degree is at most 15−j: Σ_t t^h g(t)=−[t^(16−h)]g for 0≤h≤j<16, as the other possible exponents are below 32 and the zero-power sum is zero in F17. Thus M7, M8, M9 imply degrees at most 8, 7, 6 respectively. Here Mj used as a vanishing property includes all lower degrees. Individual directional moment forms used below are explicitly of exact homogeneous order j.

The attached standalone integer catalogue gives the following exact bounds on *positive* q, with uniform profile q=0 treated separately:

    max reduced degree       minimum q       maximum q
            8                   16              276
            7                   34              204
            6                   68              204

To check exhaustively, first center every true octic by argument translation (the degree-seven coefficient can be set to zero). The same search automatically includes all polynomials of degree≤6, without needing to center them. Write g(x)=E(x²)+xO(x²) with deg E≤4, deg O≤2. Exhaust all 17³ O. At each of the eight pairs ±1,…,±8, the residue o=xO(x²) is fixed, and the test directly finds every e with both least residues e±o in 0..9. The value at zero and any four distinct pair-square values determine E. Choose the four pairs with the fewest feasible even values, exhaust their finite choices and evaluate the other four by exact Lagrange interpolation. Test integer mass 68 and q on all entries. The eight squares are distinct mod 17. A centered *true* septic instead kills its degree-six coefficient by translation: enumerate all 17⁴ odd parts with nonzero lead and take deg E≤2, so zero and any two pair squares suffice. Translation preserves both the mass and q and centering covers the correct affine orbits. The degree-≤6 vs true-octic split in the first search is checked from −Σ_t g(t)t⁸. Raw catalogue rows stop only at complete local coverage, not cutoffs. The attached replay verifies arithmetic of each proof branch as well.

## 4. Both eighth moments vanish

If the exact order-eight directional moment form of Y is nonzero, it vanishes on U(Y), by uniformity there. Any projective line with more than eight points of U(Y) must divide this form, by restricting to the binary homogeneous degree-eight form on that line. There are at most eight such lines; each k_a≤10. From (1) and q_X≤276,

    884u+77,452 ≤ 8·19,380 + 16·276, so u≤92.            (3)

If X has zero exact eighth form, its profiles have degree≤7. The previous universal u≤131 implies H_X≥176. Equation (2) with L=34,C=204 gives |D(X)|≥107, contradicting (3) on Y. Thus the eighth statuses must agree.

Suppose both eighth forms are nonzero. Then both uniform-normal sets have size at most 92. Also every projective line has at least four points of D(X), by the prior small-pencil M8 gate applied to the nonzero eighth form of Y. Therefore all k_a in (1) are between four and ten. By the projective point-pair count,

    Σ_a(k_a−5)(k_a−8) = u² − 217u + 12,280.

Terms above eight are at most 10 each and occur at most eight times; terms from five to eight are nonpositive; terms at four equal 4. Thus h, the number of four-secants, satisfies 4h≥u²−217u+12,200. This implies h>92 for all 0≤u≤92, by monotonicity of the right side on that interval. At most 92 of those four-secants can carry q_X=0, since there are at most 92 normals in U(X). Every other such line contributes at most −64 to Σ(k_a−8)q_X, because q_X≥16 whenever positive. The possible positive contribution from the at most eight large secants is at most 16·276. By (1),

    884u−77,588 ≤ 16·276 − 64(h−92).

But required minus allowed is at least 16u²−2,588u+107,308 =16(u−647/8)²+10,623/4, strictly positive. There is no such pair. Both eighth forms, and hence all mixed moments of order eight, vanish (multinomial coefficients are nonzero mod 17 in these degrees).

## 5. Neither ninth form is zero, and then neither uniform set is large enough

Suppose the ninth form of X is zero. Its profiles now have degree≤6, so (2) with L=68,C=204,H=176 gives |D(X)|≥129. Thus u=|U(Y)| is 129, 130 or 131. From (1) the total weighted deficit relative to ten is 116,348−884u. Each nonuniform X normal carried by a line with k_a≤9 spends at least 68. Of at least 176 nonuniform X normals, at least 176−floor((116,348−884u)/68) must therefore lie on ten-secants. In order of u these lower bounds are 142, 155, 168. But the nonnegative integer polynomial (k−5)(k−6) equals 20 at k=10. Summing it gives the upper bound floor((u²−181u+9,210)/20) = 125, 129, 133, respectively. Contradiction. Interchange the mates.

Now both ninth forms are nonzero. At most nine lines can contain ten points of U(Y), since each such line is a factor of the ninth form. All other k_a≤9. With the now-certified q_X≤204, (1) yields 884u+77,452≤9·19,380+9·204, or u≤111. Same on the other side. But then at least 307−111=196 X normals are nonuniform. Use (2) once more with L=34,C=204,H=196 to get Σq_X²≤3,252,984, Σw_X²≤46,750, and |D(X)|≥112>111≥|U(Y)|. This is the contradiction.

## 6. Separate conditional consequence for the actual 12-plane branch

For the remaining actual-12-plane branch, call its 12-rich member X and the other member Y. In this section only, assume Y has **global** plane cap nine. The ROOT-K10-RICH type-A injective chart alone gives cap nine only for normals in the marked pencil; it does not supply the global assumption. WEIGHTED-K11-CAP9 with STRUCTURE gives K(Y)≤10 under the global assumption. Prior ONE-RICH-EIGHTH proves M8(Y)=0. The universal 131 bound for |U(Y)| uses (1) with q_X on the opposite (possibly high) mate and only the global variance, not a cap-nine variance bound for X. Thus Y has at least 176 nonuniform normals, and (2) gives |D(Y)|≥107, so |U(X)|≥107. If the eighth form of X were nonzero, at most eight U(X) pencils could have more than eight roots; the known K(X)≤11 and q_Y≤204 would give

    884|U(X)|+77,452 ≤ 8·19,380 + 24·204,

or |U(X)|≤93. Thus **M8(X)=0 also in the actual-12-plane branch**. This does not exclude that branch or force ninth vanishing. For the proposed further use, note that the exact type-A horizontal chart fixes M(Y) through degree nine on its horizontal pencil, not globally.

## Reproducibility

Copy NEITHER-RICH-BOTH-LOW.cjs to a .cjs file and run with Node. Compare its single-line JSON against NEITHER-RICH-BOTH-LOW-EXPECTED.jsonl. Both the local profile table and exact arithmetic are generated from scratch (no private input dataset beyond the previous theorems stated in §1). The basic energy identities are projective point-pair counts, related to the Fourier/blocking-set framework in [Malikiosis 2023](https://link.springer.com/article/10.1007/s43670-023-00078-2); the low-size prime-three-dimensional comparator is [Ferguson–Iosevich, arXiv:2610.30712 §11](https://arxiv.org/html/2610.30712v1#S11). This checkpoint does not assert a priority claim or external review.
