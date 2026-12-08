# Proof of the size-64 case

Write the binary vector space additively. For $X\subset V$, let
$W_X(u)=\sum_{x\in X}(-1)^{u(x)}$ on the dual $V^*$.
A spectrum of $X$ is a set $L\subset V^*$ of size $|X|$ whose differences
of distinct elements lie in $Z_X=\{u:W_X(u)=0\}$. A tiling pair $X,T$
has unique representations $x+t$ for all of $V$.
The Fourier transform of the convolution gives $W_X(u)W_T(u)=0$
for every nonzero $u$. In particular, a size-$|X|$ clique on differences
in the nonzero Fourier support of $T$ is a spectrum for *every* complement
$X$ of $T$ in $V$. Translation of $X$ does not change $Z_X$; ambient
affine maps transport spectra by the dual inverse of their linear part.

**Theorem.** Let $E\oplus T=G=\mathbb F_2^{10}$ and $|E|=64$. Then $E$
is spectral.

Translate $T$ to contain zero and let $r=\dim\langle T\rangle$,
so $|T|=16$. If $r=10$, use
[Theorem 2 of the 16-point note](https://github.com/ConfusedDuckCollectibles/Research1/tree/223c2c720c98fde3c9d2b92bd02cc445a205cfc2/discoveries/linear-binary-tiles-16):
$E$ has a subgroup tiling complement, and the annihilator of that subgroup
is a spectrum for $E$. This leaves the following two cases.

## 1. Fiber lifting

Let $G=H\oplus J$ with $T\subset H$. For $j\in J$, set
$C_j=\{x\in H:x+j\in E\}$. Each $C_j\oplus T=H$, and all have the
same size. Suppose they have one common spectrum $L\subset H^*$.
Then $L\times J^*$ is a spectrum of $E$: if the $H^*$ components
differ, each fiber contributes zero, and if they coincide and the $J^*$
components differ, the character sum of $J$ is zero. The size is
$|L||J|=|E|$.

## 2. Partner rank at most eight

Choose an eight-dimensional $H\supseteq T$. There are four 16-point
complements in the fibers. By
[Theorem 1 of the 16-point note](https://github.com/ConfusedDuckCollectibles/Research1/tree/223c2c720c98fde3c9d2b92bd02cc445a205cfc2/discoveries/linear-binary-tiles-16),
$T$ itself has a linear complement in $H$, so put it in graph form
$T=\{(x,f(x)):x\in\mathbb F_2^4\}$.
Remove constant and linear terms of $f$ by translation and a shear.
A change of output coordinates collects a basis of the nonzero coordinate
polynomials in the first $s$ output coordinates. The other output
coordinates are zero, so a positive support clique of size $2^s$ in the
reduced graph can be multiplied by the full $4-s$ complementary output
dual to give 16. For cubic-or-lower graphs, every graph of rank $s$ so
obtained corresponds to a dimension-$s$ subspace in the ten-dimensional
space spanned by the six quadratic and four cubic squarefree monomials.
Every basis for the same subspace gives an equivalent graph.

Use `graph8/cubic-*.cpp`. For output frequency $v$ a candidate input
frequency lies in the Walsh support of the Boolean component $v\cdot f$.
The support over output frequency zero consists only of the zero input
frequency. The size-$2^s$ clique through zero therefore consists of a
choice of one input frequency for each output frequency; the search checks
all pairwise differences. The two enumerators use opposite monomial pivot
conventions, different search ordering, and check the positive answers.
The counts for $s=0,1,2,3,4$ are 1, 1023, 174251, 6347715 and 53743987.
All pass except 1680 rank-four subspaces. The failure lists agree after
converting to row spaces; `affine-four.py` verifies that each exceptional graph
is an affine image of the explicit 16-point set $B$ in `pilot.py`,
the partner used in [Colle’s dimension-eleven construction](https://mathematics.distributed.systems/problems/open-fuglede-spectral-tiling.html). The checker
constructs a bijection on the points, extends it on an affine basis, and
verifies the relations and rank.

If $f$ has a nonzero quartic term, the output dual splits by whether that
quartic coefficient is zero. The zero half restricts to a three-output
degree-at-most-three graph, including any possible inert coordinates.
It has a support clique of size eight. In the other half every $v\cdot f$
has odd Boolean weight, because the coefficient of the product of all four
variables is its truth-table sum modulo 2. Adding any linear form preserves
odd weight. Thus $W_T(u,v)=16-2\,\mathrm{wt}(u\cdot x+v\cdot f(x))$
cannot vanish in that half. Translating the eight-clique by any frequency
in the other half and adjoining its translate gives a 16-clique.

For $B$, directly enumerate all complements containing zero by covering
$H$ with disjoint translates of $B$. At each recursion choose an uncovered
point and branch over every compatible translate covering it; this is
exhaustive. Requiring zero loses only translations and does not change the
set of Walsh-zero masks. The C++ and Python enumerations agree: 12096
normalized complements, 1788 distinct masks. Keep inclusion-minimal masks
(606) and then inclusion-minimal intersections of pairs of those masks
(24916). Every actual pair intersection contains a kept intersection.
The explicit affine maps of $B$ transport these masks in the dual. They
give 462 representatives for the kept pair intersections. The positive
certificates are 16-frequency sets; the code verifies that for each
representative and every kept pair intersection there exists such a
frequency set with all its differences in both masks. The verifier also
checks both domination claims and that the symmetry orbits cover the full
list. For two arbitrary kept pair masks, move the first to a representative
and transport the witness back. This produces a common spectrum of any four
fibers, not necessarily the same spectrum for *every* quadruple. Fiber
lifting completes this case.

## 3. Partner rank nine

Set $H=\langle T\rangle$, with two 32-point complement fibers. Map
$\pi:\mathbb F_2^{15}\twoheadrightarrow H$ linearly by sending the 15
standard basis vectors bijectively to $T\setminus\{0\}$. Let
$S=\{0,e_1,\ldots,e_{15}\}$ and $K=\ker\pi$, of dimension six.
For each fiber $C$, its inverse image $\widetilde C$ tiles with $S$:
a unique decomposition below fixes a unique $s\in S$ above, hence
fixes the other summand. In coding theory terms $\widetilde C$ is a
perfect binary radius-one code. Its translation kernel $M$ contains $K$.

If both fibers are affine flats, write their directional 5-spaces as $U,V$.
Take a basis of each modulo $U\cap V$ and pair the basis vectors.
Their pairwise sums span a space disjoint from each of $U,V$;
adjoin a complement of $U+V$ in $H$ to get a common complementary
4-space. Its annihilator is a common 32-point spectrum.

Otherwise use one nonflat fiber and
[Östergård and Pottonen's classification](https://arxiv.org/abs/0806.2513v3)
of length-15 perfect binary codes up to coordinate permutation and
translation. Translation does not change $M$, and coordinate permutations
preserve $S$; thus some six-space of the translation kernel of a classified
representative yields the original $T$ up to linear isomorphism when
taking $S/K$. The pinned classification has 5983 representatives. Their
translation kernels are recovered both by direct translation testing and as
the annihilators of the Fourier support; the lists agree. A kernel of
dimension 11 would make the 2048-point code an affine flat, as would its
quotient fiber. No dimension-10 kernel occurs. Therefore only kernel
dimensions 6, 7, 8, 9 are needed for nonflat fibers. Their respective
representative counts are 305, 48, 17, 3.

The rank-nine finite checks use the following coverage:

1. Enumerate all dimension-six subspaces with reduced echelon matrices
   inside each kernel. For dimensions 6, 7 and 8 the raw counts are 305,
   6096 and 183515. For dimension 9 there are 788035 subspaces in each of the
   three kernels. The code uses coordinate permutations preserving the kernel
   (checked on every word), and verifies that every raw subspace is in exactly
   one visited orbit. There are 2691, 15913 and 3929 visited orbits.
2. The dual of $S/K$ is $K^\perp$ in 15 coordinates, and the Fourier
   value at $u$ is $16-2\mathrm{wt}(u)$. Each search returning a
   32-point support clique then checks the distinct points and all
   their differences. Every other case, including cutoffs, is retained.
3. Extend each relation in $K$ by a final parity coordinate (the label
   for the point 0). The resulting length-16 code consists of exactly the
   affine relations on $S/K$. Two assigned types are merged only when
   a permutation transports the entire 64-relation set. That gives an
   affine map on the 16 points: represent them by their homogenized vectors
   $(1,t)$, and note that the matched relations identify the quotient of
   the free coordinate space by their common kernel. The 210 retained
   representative types split into 174 with no exact negative result and
   36 marked for exact covers. The former 174 all get verified 32-point
   support cliques. Finding 16 frequencies in the even half suffices when
   an odd word exists, because an odd translate has nonzero cross Fourier
   differences. The verifier directly checks that the 32 frequencies lie
   in $K^\perp$, are distinct and have no difference of weight eight.
4. For each remaining 36 representatives, enumerate *all* 32-point
   complements containing zero and take their distinct zero masks.
   Two cover enumerators branch in different orders and compute the masks
   by different Walsh butterfly ordering. Their exact mask sets are
   compared, and every listed complement representative is checked for
   the unique-representation property by direct translates. Keep a
   dominating family of minimal masks. The independent pair verifier
   checks domination and checks 32 distinct frequencies against the
   intersection for every pair (including identical masks). The hardest
   enumerated class has 3096576 normalized covers, 83460 distinct masks,
   and 4929 minimal masks. No negative or timeout discharges a final case.

Each pair of fibers therefore has a common spectrum. Fiber lifting proves
the theorem. This proof does not assert a linear complement in the rank-nine
case.

## Relation to earlier work

[Ferguson and Iosevich](https://arxiv.org/abs/2610.30712) prove the
tile-to-spectral direction in dimension nine and analyze exceptional
16-point partners. The rank-nine construction here needs a *common*
spectrum for two complements of one partner, which does not follow from
each being spectral on its own. This note also uses the public classification
of perfect binary codes and the preceding Research1 16-point result.
For the tile-to-spectral implication in dimension ten, the tiling size must
be a power of two. A tile of size at most eight has affine span of
dimension at most seven and tiles that span by restricting to one coset.
Its spectrum there, from Ferguson and Iosevich’s dimension-eight theorem
and the lower-dimensional cases, extends to ambient characters. The
16-point result cited above and [Kadowaki's large-tile theorem](https://arxiv.org/abs/2610.24022)
for size at least 128 cover the other sizes apart from 32. Thus 32 is the
only remaining size in this direction. This note does not claim the
converse, the 32-point case, or priority.
