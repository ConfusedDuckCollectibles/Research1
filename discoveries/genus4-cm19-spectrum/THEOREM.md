# The upper genus-four Serre bound is never attained in discriminant −19

For every prime power q, write m=floor(2 sqrt(q)). If m²−4q=−19, there
is no genus-four curve with q+1+4m rational points. In fact
N_q(4) ≤ q+4m−1, since defect one is also impossible in genus four.
This is a global nonattainment statement, not an exact formula for N_q(4).
In particular N_78125(4)≤80360, not an asserted equality. The lower
Serre bound is attained exactly when q=78125; there the explicit
curve below has 75890 points.

## Step 1: elliptic fourth powers exhaust a potential equality

As in Serre's argument, shift the four real Frobenius roots by m+1.
They are strictly positive, their product is a positive integer, and
for defect zero their sum is four. AM–GM forces them all to equal one.
Thus the Frobenius polynomial is (T²+mT+q)^4. Characteristic 2 is
impossible by reduction of m²+19=4q modulo 8 (q=2 is also impossible).
If p=19 then 19 divides m, so v_19(m²+19)=1, and e=1 would give m²=57.
For p different from 2 and 19, this is an ordinary elliptic type
with Frobenius order O=Z[w], w²−w+5=0, already maximal. The class
number is one, as seen by the unique reduced positive primitive
binary quadratic form (1,1,5) of discriminant −19. The ordinary
Deligne/Hermitian equivalence identifies the principally polarized
objects with Schiemann's 12 rank-four unimodular classes. The labels
7 and 10–12 split explicitly (7 into two degree-one blocks on
coordinates 1,3 and 2,4; 10–12 split by their first coordinate).
For the classification reference see Howe, arXiv:1108.5393, §4,
and the original catalogue reproduced at
https://ewhowe.com/misctext/disc-19dim4.txt .

## Step 2: exact Igusa specialization

Use E: y²+y=x³−38x+90 with eta=dx/(2y+1). Its invariants are
c4=1824, Delta=−19³, j=−884736; this is the curve with Cremona label
361a1 and CM by O. All elliptic endomorphisms are defined over K=Q(w).
For each Hermitian H, the symplectic pairing in its complex period
lattice O^4 is the w-coefficient of conjugate(x)^T H y. If B1,B2
are the period blocks before scaling by the elliptic period, put
Z=B1^(−1)B2. For S(Z)=16 sum_even theta^16−(sum_even theta^8)^2,
the scalar in the eighth power of the wedge of the four copies of
eta is s_H=S(Z)(1824/E4(w))^8/det(B1)^8. The formula comes from
c4=(2π/Ω_E)^4 E4(w) and the weight-eight differential change.
The powers eliminate the period sign/phase ambiguity.

At every prime away from 19 the displayed differential is integral
for a good elliptic model; product polarizations and endomorphisms
extend there. At 19, complete the square using Y=y+1/2 and scale
X=x/u², Y'=Y/u³ with u⁴=19. The new short coefficients are −2 and
u²/4; its discriminant is −1. Thus the old basis has
eta=u^(−1)eta_good, and s_H is u³² times an integral value.
The integral weight-eight form therefore has scalar in O.
Two independent ball computations recover the same a,b in s_H=a+bw.
The second computation uses a different integral symplectic basis,
direct even characteristics rather than the addition formula, and
an independently bounded E4 q-series.

Crucially, use the *primitive* form of Theorem 5.8 of
Kirschmer–Narbonne–Ritzenthaler–Robert (arXiv:2004.08315), not raw S:
J=−S/(2^6×3^2×5×7). The theorem applies in every odd characteristic,
and the odd factors must be divided out before reducing. The
integer coefficients of J (up to global sign) are in spectrum19.json.
Factoring their norms and checking both roots of w²−w+5 shows that
the ordinary split exceptional characteristics are 5,7,17,43,73.
In characteristic five exactly label 9 vanishes at both roots.
The polarized product is indecomposable after reduction: a principal
splitting is a self-adjoint idempotent in M4(O); since E is ordinary
and its geometric order remains O, this condition is unchanged.
Only the necessary direction of the residue test is needed for the
upper bound, and the converse is checked at p=5 by the explicit
opposite-twist curve below.

## Step 3: the all-exponent sieve has only q=5^7 left

For a split exceptional p, the elements pi=(m+sqrt(−19))/2 and its
conjugate have coprime ideals above p because p is not 19. Therefore
pi=±alpha^e or ±conj(alpha)^e for a norm-p generator alpha.
The coefficient of w in alpha^e is divisible by its coefficient in
alpha, so only generators of norm p with w-coefficient ±1 matter.
Up to sign and conjugation these are a+w with a>=0; the exact equation
a²+a+5=p leaves p=5,7,17. The corresponding Lucas sequences
U_e=(alpha^e−bar(alpha)^e)/(alpha−bar(alpha)) must equal ±1.
The trace and norm are coprime and nonzero; the ratio is not a root of
unity by the distinct split valuations. Bilu–Hanrot–Voutier
https://doi.org/10.1515/crll.2001.080 excludes e>30. The exact recurrence
through 30 leaves just one instance satisfying m=floor(2sqrt(q)):
q=5^7 with m=559.

## Step 4: the remaining geometric Jacobian has the wrong sign

Let E+ be y²=x³+3x+2 over F5 with trace +1. Its seventh Frobenius
trace is −559, so the potentially optimal PPAV over F78125 is the
base change of A+=(E+^4,H9). There is only one rational polarized
class for this geometric H9 in the pure E+ isogeny class by the
Hermitian classification (the Frobenius is scalar as an O-action).

A+ is not itself a Jacobian over F5. If it were Jac(C), the first
coordinate vector of H9 has norm 2. Its corresponding map E+→Jac(C)
has Rosati composition [2], so its adjoint applied after Abel–Jacobi
gives a degree-two map C→E+. A base point exists since C would have
N5=2. The branch divisor has degree six by Riemann–Hurwitz. The square
root line bundle has degree three; translation makes it O(3∞)
since multiplication by 3 is bijective on E+(F5), a group of order 5.
Hence C admits z²=f with f in the six-dimensional space
L(6∞)=<1,x,x²,y,xy,x³>. The pole at infinity is order 5 or 6
(the branch section must have six distinct geometric zeros).
The two integer programs direct_cover_gate.py and elliptic_witness.py
independently check F5 and F25 point-count gates. In the all-scalars
version 15,000 functions are tested, 1,200 give N5=2, and none gives
N25=62 as required by (T²−T+5)^4. For a smooth genus-four cover the
simple branch zeros contribute one point, and the pole contribution
is one for degree five and 1+chi(c6) for degree six, so this check
cannot miss a genus-four normalization.

The opposite sign does occur. The explicit biquadratic normalization

    y²=2(x³+3x+2),  z²=2(x³−x²−1)

has genus four, since the cubics are squarefree and coprime and
the two branch sets share only infinity. Independently verified
direct quotient counts give N_{5^i}=(10,62,70,502) for i=1,2,3,4,
so its Jacobian has polynomial (T²+T+5)^4 by Newton identities and
reciprocity. Its H9 polarization is identified uniquely by the
characteristic-five Schottky residue. Its geometric curve is
nonhyperelliptic: otherwise twisting its hyperelliptic involution
would produce A+, contrary to the exhaustive degree-two gate.

Finally strong Torelli gives the sign obstruction: over odd
characteristic, for a nonhyperelliptic C whose Jacobian is a
principally polarized form, the central -1 is not induced by a curve
automorphism. Thus the nontrivial scalar quadratic twist of Jac(C)
cannot be another curve Jacobian. The obstruction remains nontrivial
under an odd-degree extension, in particular degree seven. Hence
A+ over F78125 is not a Jacobian, excluding the last possibility.
See Ritzenthaler, https://doi.org/10.1112/S1461157009000576, Thm. 1.1
(Serre's statement is for genus g). The explicit opposite curve has
75890 points over F78125, attaining the lower Serre bound. There are no
other lower-bound equality cases: shifting m+1 minus the real roots
forces the trace +m elliptic fourth power, and the geometric residue
exclusions and exponent sieve do not depend on the trace sign.

For the resulting additional one-point improvement, the exclusion of
defect one in genus>2 is classical (Howe–Lauter,
https://doi.org/10.5802/aif.1990, discussion on p. 16). No assertion
is made that defect two is attained. The work is computer assisted,
and human peer review has not been obtained.
