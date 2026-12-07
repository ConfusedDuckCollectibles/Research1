# A computer-assisted determination of N_29(4)

For a smooth, projective, geometrically connected genus-four curve over F_29, the maximum number of rational points is **67**. This is a reproducible preprint result, not externally peer reviewed.

## 1. Lower bound and the six remaining types

[Howe's published range](https://arxiv.org/abs/1108.5393) and the [manYPoints record](https://manypoints.org/Details.aspx?g=4&q=29) give 67–68. The known witness is y²=x³−3x+18, z²=y+7x³+6x²+2x−10. The direct replay checks 65 affine points and two at infinity. Its elliptic cubic is squarefree and the norm of the second radicand is squarefree of degree six, giving six simple branch points and genus four.

For 68 points the real Weil polynomial has roots t_i in [−2√29,2√29] of sum −38. The four roots u_i=t_i+11 are positive and sum to 6. Maclaurin gives e₂,e₃≤13.5 and e₄≤81/16, hence integer bounds 13,13,5. Exact root isolation in this grid gives:

| Real Weil polynomial | Exclusion |
|---|---|
| (T+10)²(T²+18T+78) | genus-two double-cover check |
| (T²+19T+89)² | Hermitian involutions and genus-two double-cover check |
| (T+10)²(T²+18T+79) | resultant one |
| (T+9)(T+10)(T²+19T+89) | resultant one, first factor versus rest |
| (T+8)(T+10)³ | elliptic double-cover check |
| (T+9)²(T+10)² | resultant one |

Use [Howe–Lauter, New methods](https://arxiv.org/abs/1202.6308), Theorem 2.2 and Propositions 2.5 and 2.8: the gluing exponent divides the reduced resultant of squarefree real Weil parts. A resultant-one split cannot be a Jacobian. A split with gluing exponent dividing two either is impossible or forces a double cover of one factor; for a multiplicity-one elliptic factor the map has degree dividing the exponent. Thus the mixed row can cover only genus two of point-count pair (50,758) or (48,790), and the elliptic row can cover only an elliptic curve with 38 points.

## 2. Elliptic row

The two short Weierstrass classes (a,b) with 38 points are (1,6) and (4,12), by enumeration modulo rational scaling. A quadratic cover with genus four has simple branch divisor of degree six and branch line bundle of degree three. Translation normalizes the latter to 3O since [3] is bijective on E(F_29) of order 38. The Kummer radicand is in L(6O), spanned by 1,x,y,x²,xy,x³. Poles of order at most four cannot produce six odd valuations. Normalize the highest nonzero coefficient to either 1 or the fixed nonsquare 2. Direct and independent bitset checks over 84,873,720 settings find that every radicand reaching the point threshold is an algebraic square (1,682 settings), so none gives a connected double cover. The bound counts a zero as one here because a genus-four cover with these pole orders necessarily has simple finite zeros.

## 3. The quadratic-square row

Let pi have polynomial T⁴+19T³+147T²+551T+841. It is irreducible and ordinary (the middle coefficient is prime to 29). Put t=pi+29/pi and phi=t+10. Then phi²=phi+1. The Frobenius/Verschiebung order is O_F[pi] for F=Q(√5); the relative discriminant t²−116 has norm 149, prime, which proves maximality. The absolute discriminant is 3725. The quartic Minkowski bound is below 10, and prime factorizations above 2,3,5,7 show least prime-ideal norms 16,81,25,49, so the class number is one.

Under Deligne's ordinary equivalence, the lattice for this isogeny class is a torsion-free rank-two module over the maximal CM order, hence free. A pure imaginary codifferent generator is 1/(√5(2pi−t)); multiplying by a real unit adjusts its signs to the canonical CM type. Therefore a principal polarization is given by an integral positive-definite unimodular Hermitian form H. The norm map on real units covers the totally positive real units, so normalize det H to one by rescaling the second basis vector. The integral rank-eight trace lattice has determinant 3725²; the dimension-eight Hermite constant 2 gives a vector with Tr_F h(v,v)≤7. Such a vector is primitive: a common nonunit divisor would force Norm_F h(v,v)≥16, impossible by AM–GM. Extend it to a basis, with first diagonal a. There are 13 totally positive a with trace at most 7. After determinant normalization and a column addition, the off-diagonal c is represented modulo a times the CM order, and the second diagonal is (1+c c̄)/a. There are 64 integral residue forms.

The certificate supplies an explicit vector v of Hermitian norm one for 14 forms and of norm two for 50. The verifier re-enumerates all residues and verifies identities independently in the rational Frobenius basis. Norm one splits off a principally polarized factor, impossible for a Jacobian. For norm two, the integral reflection I−v(v*H) is a noncentral polarized involution, with both eigenspaces of K-dimension one. By strong Torelli either it or its negative is induced by a rational curve involution. Its quotient has genus two and real Weil polynomial T²+19T+89, hence point-count pair (49,775).

## 4. Genus-two bases and covers

Both mixed-row quotient polynomials reduce mod 2 to (T+1)^4. The six-point Weierstrass permutation representation adds two trivial composition factors to the action on 2-torsion, so every cycle length is a power of two. Without a rational branch point, there must be a conjugate pair over F_29²; PGL₂ sends that pair to the roots of x²−2. Therefore the exact search over monic quartics times x²−2, both twists, suffices for that chart. With a rational branch point move it to infinity and center the quintic, testing both twists. Odd point count 49 guarantees a rational Weierstrass point. F_29/F_29² counts and squarefreeness followed by full rational projective binary-sextic transport give exactly four distinct relevant bases:

| Base y²=f(x) | N1 | N2 |
|---|---:|---:|
| x⁵+21x³+x | 50 | 758 |
| 2x⁵+28x³+11x²+12x+1 | 48 | 790 |
| x⁶+27x⁵+22x⁴+14x³+24x²+9x+1 | 48 | 790 |
| 2x⁵+6x³+18x²+7x+1 | 49 | 775 |

Each genus-four double cover has a simple branch divisor B of degree two and a degree-one branch line bundle L. When O is a rational Weierstrass point, write L as D+(1−m)O for its reduced Mumford divisor D of degree m≤2. The function u(x) associated to D has divisor D+iD−2mO, where i is the hyperelliptic involution. Multiplying the radicand by u² gives div(phi)+(2m+2)O=B+2iD; thus we may overcount all phi=A(x)+b y in L(6O), deg A≤3. For the sextic use the two rational points at infinity P,Q, with P the positive expansion of y/x³. By Riemann–Roch L+P has an effective representative D+kP+lQ, where D is finite and m+k+l=2. The product u of the degree-m x-coordinate factors with multiplicities has div(u)=D+iD−m(P+Q), giving div(phi)+2(m+k−1)P+2(m+l)Q=B+2iD. Thus phi is in L(2P+4Q). Its basis is the five free coefficients of A+(b₀+b₁x)y, imposing A₄=−b₁ and A₃=−b₀−(f₅/2)b₁. Both five-dimensional spaces allow normalizing one highest nonzero free coefficient to 1 or 2.

In each search an initial upper gate counts each affine zero optimistically as two rational lifts. Branch degree is then computed by odd valuations (two required), and actual rational lift counts use the square class of the local unit at every even valuation. Two independent implementations agree:

| N1 | Settings | Upper gate | Branch degree two after gate | Largest count among those |
|---:|---:|---:|---:|---:|
| 50 | 1,465,082 | 21,493 | 38 | 66 |
| 48 (quintic) | 1,465,082 | 8,385 | 10 | 66 |
| 48 (sextic) | 1,465,082 | 7,517 | 8 | 66 |
| 49 | 1,465,082 | 13,439 | 10 | 66 |

Hence neither remaining genus-two cover row can give 68 points, proving the bound.
