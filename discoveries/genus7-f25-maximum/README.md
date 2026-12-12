# Exact maximum: 84 points for genus seven over F25

**The largest number of rational points on a smooth, projective, geometrically connected genus-seven curve over F25 is 84.** The 84-point example was already known ([manYPoints](https://manypoints.org/Details.aspx?g=7&q=25)). Our contribution is the upper bound. An [explicit 84-point construction](../genus7-f25-maximal-genus2-double-covers/#a-simple-84-point-witness) is also available in this repository. This is computer-assisted, prepared with AI assistance, and not externally peer reviewed.

Our previous [point-count and Weil-type reductions](../genus7-f25-86-exclusion/) and [85-point exclusions](../genus7-f25-85-ordinary-det5-exclusion/) leave just the shifted real Weil polynomial `(x−5)(x−1)^6`, where x=F+V+10. Here we exclude it. Its first two point counts would be 85 and 465.

## Polarization and the lattice census

Write E for the ordinary elliptic curve of trace −9, with E(F25) of order 35, and E′ for the elliptic curve of trace −5, with 31 points. The Jacobian has complementary factors A (isogenous to E⁶) and E′. The shared gluing kernel is killed by 4: x−1 kills A and is multiplication by 4 on E′. The induced polarization on the embedded E′ equals d times its principal polarization and gives a map C→E′ of degree d, by the standard Jacobian argument (use the transpose of the embedding after choosing a rational base point on C). Thus d divides 4, and d≤2 implies at most 62 points. Necessarily d=4 and the common kernel on A is isomorphic to E′[4] as a group scheme over F25.

On the A factor the order O=Z[w] is maximal of discriminant −19 and class number one, with w²−w+5=0 and F=w−5. The gluing identifies the action of w on E′[4] with F+5. This satisfies the relation modulo 4, since the Frobenius polynomials T²+5T+25 and T²+9T+25 agree modulo 4. Modulo 2, T²+T+1 is irreducible; thus E′[4] is free of rank one over the unramified quadratic ring O/(4) (lift a cyclic vector from modulo two). The characteristic-five issue does not enter this four-primary identification. The associated Hermitian rank-six module has determinant four and cyclic discriminant. As in the previous [determinant-four reduction](../genus7-f25-85-ordinary-det4-exclusion/), it is the complement of a norm-four vector in an integral unimodular rank-seven module: the norm from (O/4)× onto (Z/4)× gives the required anti-isometry.

Enumerate the norm-four vectors up to sign in all 5,225 [Schiemann rank-seven classes](https://www.math.uni-sb.de/ag/schulze/Hermitian-lattices/D-19/dim7.gz), checking the exact Gram determinants, the listed shells through norm four and all vectors through norm ten. Discard each complement having a degree≤2 map to E, or a birational pair of maps with determinant≤5. In the remaining marks the selected pair is one of:

| Determinant | Degrees | Cross term, up to sign and conjugation |
| --- | --- | --- |
| 6 | 5,5 | 2w−1 |
| 7 | 3,4 or 5,6 | w or 1+2w respectively |
| 8 | 3,3; 3,5; 4,7; or 7,9 | 1; 1+w; 2w; or −5+3w respectively |
| 9 | 4,4 | 1+w |
| 10 | 5,6 | 2w |

As in the prior analyses, a pair with finite map degree e onto its normalized image has all its Gram entries divisible by e, with e smaller than both degrees in an independent pair. The census excludes all such divisibilities. An independent birational pair with determinant D gives an image of arithmetic genus D+1.

## Surface exclusions through determinant eight

The earlier 85-point [determinant-six result](../genus7-f25-85-ordinary-det4-exclusion/) and [determinant-seven result](../genus7-f25-85-ordinary-det5-exclusion/) apply without alteration: their exclusions used only the rational point count, not the 85-point Weil type. A determinant-eight image has total geometric delta two, so its rational point-count windows are the same as before, but over F625 one needs 463–467, rather than 465–469. We stop at 468, recording a lower bound when stopped early. The two (4,7) systems have already been checked in direct and packed arithmetic, stronger than needed since all candidates reached at least 470 in the previous result.

The published [determinant-eight construction](../genus7-f25-86-exclusion/) gives the line-bundle systems for (3,3), (4,7) and (7,9). For (3,5), if G_u denotes P=u(Q), choose 4V+G_u−4H with u=1+w or its conjugate. Add G_(−u) to obtain the 6V+10H envelope, using G_u+G_(−u)∼2V+14H. The envelope degree on the companion graph is 52, so the two disjoint restriction sets of 53 points suffice to remove it exactly. The computed dimension is eight. As in the other cases all rational twists are translates because the polarization degree is a power of two and the elliptic rational group has odd order 35. All seven systems fail the extension-field point count in every admissible singularity regime.

## Closing the remaining 44 marks by symmetry

There are 28 determinant-nine marks and 16 determinant-ten marks. The checker constructs and verifies a marked isometry for each of the 44: eight have an order-two witness (ambient trace 3), fourteen an order-three witness (ambient trace 1), and twenty-two an order-five witness (ambient trace 2). These traces are over the quadratic field K = Q(√−19) acting on the ambient rank-seven module. Every witness fixes the marked line, hence acts trivially on its discriminant and, by unimodular gluing, also on the discriminant of its orthogonal complement. Its action on A therefore preserves the original gluing and extends with identity on E′ to the principally polarized Jacobian. Strong Torelli realizes the resulting action on C up to the sign on the Jacobian. In odd order it realizes it without sign. The quotient genus equals the dimension of the invariant Jacobian, also in the wild case, by the usual prime-to-characteristic norm and pullback argument.

- **Order three.** Since Φ₃ is irreducible over K, trace 1 in ambient rank seven gives a fixed subspace of rank three (two irreducible degree-two blocks). Removing the fixed marked line and adding the fixed E′ leaves invariant dimension three. A degree-three map from genus seven to genus three must be étale by Riemann–Hurwitz. Its rational fibers contribute zero or three points, contradicting 85.
- **Order five.** Φ₅ is irreducible over K. The ambient fixed rank is again three, retained after replacing the fixed marked line by E′. For the degree-five quotient of genus three, Riemann–Hurwitz would require 12≥20, even allowing wild ramification.
- **Order two.** Ambient trace 3 gives dimensions 5 and 2, unchanged after replacing the marked line by E′. If the isometry itself came from the curve, the quotient genus would be five, impossible. Therefore the curve involution acts as the *negative* isometry on the Jacobian, with genus-two quotient D and with action −1 on the elliptic factor E′. The following parity argument excludes precisely this sign.

### The ramification parity argument

The degree-four map C→E′ induced by the elliptic quotient is equivariant for the curve involution and a negation on E′, possibly followed by a translation. It follows directly from the Abel–Jacobi construction: changing the base point adds a fixed translation. Since E′ has 31 rational points, multiplication by two is invertible on its rational group. Changing the origin removes that translation. The involution on E′ then has quotient P¹, and its four branch points form a rational point and a single closed point of degree three: the Frobenius polynomial on the 2-torsion is T²+T+1.

The induced map D→P¹ has degree four. Moreover C is the normalization of the fiber product of D and E′ over P¹: the quadratic elliptic function-field extension is not contained in the invariant field of D because the involution acts nontrivially on it. All covers here are separable (characteristic five). Over a branch point of E′→P¹, each point of D contributes one geometric branch point to C→D exactly when its multiplicity in that fiber of D→P¹ is odd; this is the local description of a tame quadratic extension by a square root. A degree-four fiber can have zero, two or four odd parts.

Riemann–Hurwitz for the double cover C→D gives exactly eight geometric branch points. If a is the odd-part count above the rational branch value and b the common odd-part count above each of its three conjugate companions, then a+3b=8 and a,b∈{0,2,4}. The only possibility is a=b=2. Thus the only possible rational branch points of C→D come from a Galois-stable set of exactly two geometric points, giving either zero or two rational branch points. All other rational fibers of the double cover contribute zero or two rational points. Therefore #C(F25) is even, contradicting 85.

The resulting maximum is 84. Our claim is about this particular finite field and genus, not a new universal upper bound.

## Verification

Run `bash replay.sh` with Bash, Python 3, curl and a C++20 compiler. It obtains the pinned source and original table, replays the lattice and fixed-mark computations, and checks the direct and packed finite-field traversals. The preceding linked results supply the earlier Weil-type exclusions and their own replays. See [Howe–Lauter](https://aif.centre-mersenne.org/articles/10.5802/aif.1990/) and [Howe's point-bound methods](https://arxiv.org/abs/1202.6308) for the standard geometric reductions.

