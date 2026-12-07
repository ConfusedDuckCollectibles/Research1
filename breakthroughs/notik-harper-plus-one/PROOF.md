# Proof of Notik’s Harper-plus-one conjecture

**Theorem.** For every integer n >= 10, a positive integer n-tuple with
distinct subset sums has largest entry at least H(n)+1, where
H(n) = sum from j=0 to n-1 of binomial(j, floor(j/2)).
By Malek's rounding-at-threshold theorem the same statement holds for
positive reals with unit-separated subset sums. Known cases n=6–8
(Notik's exact optima 24, 44, 84) and n=9 ([Malek's proof](https://doi.org/10.5281/zenodo.24741752);
see also [Schubr](https://doi.org/10.5281/zenodo.24803361)) then give
[Notik's conjecture, §7 item 4](https://arxiv.org/abs/2611.17360)
for its full stated range n >= 6. The proof is about the strict
bandwidth bound, not the asymptotic Erdős problem or the exact optima.

The key step is to lift a fixed pattern of lexicographic boundary words,
not to run a finite check in each successive dimension.

The setup follows [Harper's vertex-isoperimetric theorem](https://doi.org/10.1016/S0021-9800(66)80059-5),
the [bandwidth bound of Costa and Della Fiore](https://arxiv.org/abs/2609.27941),
and the tight-prefix approach in [Schubr, Appendix A](https://doi.org/10.5281/zenodo.24803361).
The new shortening is that the collision only needs two values in a
lower-dimensional cube, not their individual index sets.

Suppose positive integers x1 < ... < xn have distinct subset sums
and xn <= H(n). Let P_d(s) be the first s sets in order of their sums
on the first d weights, with last value v_d(s); write N for closed cube
neighborhood. F_d(s) is the smallest size of a neighborhood of s
vertices of the d-cube. Harper computes it using the order by cardinality
then lexicographically increasing tuples. Each edge of the sum-rank
ordering has rank length at most H(n). At a critical lower cut k with
F_n(k)=k+H(n), we obtain N(P_n(k))=P_n(k+H(n)), and the last vertex of
that neighborhood must be the extension of the rank-k vertex by n.
Consequently xn=H(n), the lower critical vertices never contain n, and
every integer between the values at ranks k and k+H(n) is included.

## 1. Section rules

A nonempty newly added set U creates precisely the neighbors U with a
new index greater than max U. This holds because an upper neighbor's
smallest-weight immediate predecessor is the one obtained by deleting
its largest index. In particular, a repeated neighborhood at consecutive
nonempty ranks forces the second set to contain the top index.

Split any additive prefix P_d(s) by its largest bit and let c_s be the
count in the upper section. The exact upper section of N(P_d(s)) is
P_(d−1)(s−c_s): all those masks enter by flipping the bit, and no others
can enter, since any neighbor of the original prefix has total value
at most v_d(s)+xd. The lower section is N(P_(d−1)(s−c_s)).
In particular if N(P_d(s))=P_d(t), then c_t=s−c_s and
F_(d−1)(c_s)<=s−c_s, F_(d−1)(s−c_s)<=t−(s−c_s).
These two conditions bound c_s by monotone searches in opposite
directions. The counts c_s grow by at most one per rank and
c_(2^d−s)=2^(d−1)−s+c_s by complementation.

## 2. The checked cuts and highest three indices

We use eight low critical cuts at fixed offsets
0,1,3,4,10,11,13,14 from k and eight reflected cuts. Section 5
constructs all 16 cuts in every dimension and proves the section-count
identities used below. The upper endpoints need not be critical.
Every selected lower cut is in the first tight interval.

At each lower cut divide by the bit n with counts (a,c). The section
rule yields a+c=k' (the current cut), F_(n−1)(a)<=c+H(n) and
F_(n−1)(c)<=a; the two monotone bounds agree at all selected cuts.
The upper-section counts increase by one from k+1 to k+3. Since the
endpoints omit n, rank k+2 contains n. Rank k+3 creates the two new
neighbors at ranks k+H(n)+2 and k+H(n)+3 by adding n−1 and n.
Those two ranks are in the tight interval starting at k+3, so
xn−x_(n−1)=1. The two extensions of any base mask by either n−1
or n are now globally consecutive.

In each pair of adjacent critical cuts, the second mask has largest
index n−1 (one new neighbor), and the first contains neither n−1
nor n. At any selected lower cut write the four section counts
(s0,s1,s2,s3) for neither top bit, n−1 only, n only, both.
Then s1=s2+e, where e is 0 for the first member and 1 for the
second member of the pair. The upper cutoff counts are
(c+H−s0,s0,s0,s1), because its last mask ends in n and the pairs
of two singleton extensions are consecutive. This gives
F_(n−2)(s0)<=c+H−s0 and F_(n−2)(s1)<=s0. Together with
s0+s1=a and s2+s3=c, those two inequalities already make the
four counts unique in each replay.

For first members the check gives F_(n−2)(s1+1)=s0. The next
lower-cut value is v_(n−2)(s1+1)+x_(n−1), and the first value is
v_(n−2)(s0). The section inclusion from the upper neighborhood makes
N(P_(n−2)(s1+1))=P_(n−2)(s0): apply it at the second member of
the pair, where s0 is unchanged. The first value is strictly greater
than v_(n−2)(s1)+x_(n−1) when s1>0, so its mask does not belong to
N(P_(n−2)(s1)). Thus it is obtained by appending its largest index j
to the rank-(s1+1) base; the difference of the consecutive full
values is x_(n−1)−xj=1. This forces j=n−2 and x_(n−1)−x_(n−2)=1.
Now each fixed-base triple of singleton extensions, and also of
doubleton extensions, of the three top weights is consecutive.

## 3. Two base-cube neighborhoods and the fourth weight

Write m=n−3 and split the lower cut by the three top bits. In order
empty, m+1, m+2, m+3, pair (m+1,m+2), pair (m+1,m+3),
pair (m+2,m+3), and all three, the counts are
(p,d+1,d+e,d,r,r,r,l). The upper cuts have counts
(u,p,p,p,d+1,d+1,d+e,r). Here
p=s0−d−1, r=s2−d, l=s3−r, and u=c+H−2p−d−1.
The empty and m+1 neighborhood sections give F_m(p)<=u and
F_m(d+1)<=p. Again the bounds are opposite-monotone and give a unique
tuple at each chosen cut; the two inequalities are both equalities.
The set inclusions therefore give the two exact pairs
N(P_m(d+1))=P_m(p), N(P_m(p))=P_m(u).

Let q=d+1 at cut k. The computed ranks d+1 at cuts k+3 and k+10
are q+1 and q+2, respectively. At cut k+4 the tuple still has p
empty-base masks; by k+10 it has p+1, the count of each doubleton
goes up one, and the all-three count is unchanged. The unfinished
singleton of the earlier triple fills at k+5. The last value at k+10
is v_m(q+2)+x_(m+1). Among ranks k+6 to k+9 the one no-top value
v_m(p+1) is at an end because the other three form a consecutive
doubleton triple. Since N(P_m(q+1))=P_m(p) and
N(P_m(q+2))=P_m(p+1), and N(P_m(p))=N(P_m(p+1)),
the new no-top value is v_m(q+2)+xm. If at k+9 it would give
x_(m+1)−xm=1 and a collision with the already known top gap 1.
Thus it is at k+6 and x_(m+1)−xm=4.

## 4. Closing with only two unnamed subsets

The exact pairs q→p and (q+1)→p give c_(q+1)=c_q+1. The
independent check determines a=c_q from the monotone bounds for
q→p; the reflected rank 2^m+1−q is another source of an exact
pair, with a unique c. Complementation then gives c_(q−1)=a.
Put b=q−a. Thus v_m(q)=v_(m−1)(b), and
v_m(q+1)=v_(m−1)(a+1)+xm. The check verifies F_(m−1)(a+1)=b.
The section rule on (q+1)→p gives N(P_(m−1)(a+1))=P_(m−1)(b).
Its last value is outside N(P_(m−1)(a)), since the preceding bit-m
values at rank q are below it. Therefore its earliest predecessor
is the rank-(a+1) mask, to which its largest index j was added.

The difference v_m(q+1)−v_m(q) equals the tight full-rank difference
(k+3)−k=3, since both critical values include the same x_(m+1).
Hence xm−xj=3. The gap xm−x_(m−1) cannot be 1 or 2: either is
already a gap among the three top weights, and the two disjoint pairs
would give a collision. Thus j=m−1 and
(x_(m−1),xm,x_(m+1),x_(m+2),x_(m+3)) =
(H−9,H−6,H−2,H−1,H).

The pairs (q+2)→(p+1), p→u and (p+1)→u imply c_(p+1)=c_p+1=b+1,
hence c_(q+2)=a+1, so v_m(q+2)=v_(m−1)(b+1). The lower-section
neighborhoods at b and b+1 now agree because the lower sections
of P_m(p) and P_m(p+1) agree. Thus the rank-(b+1) mask contains
bit m−1; so does rank b by the predecessor argument. Remove that
bit from both. The resulting two subsets use only weights up to
m−2, and the difference of their sums is (k+10)−k=10.

But x_(m+2)+x_(m+3)−x_(m−1)−x_(m+1)=10 as well. These top
indices are disjoint from the coordinates of the two unnamed subsets.
Adding opposite pairs to the two subsets gives an exact collision.

## 5. A fixed-word certificate for all dimensions

This section proves that the checked arithmetic facts in the argument
remain true in every dimension n >= 10. Use notation R(W) for the
one-based rank in simplicial order of a binary boundary word W;
write L(W) for the simplicial prefix ending there. In a fixed
cardinality layer, the earlier word at the first unequal bit
is the one with 1. The closed neighborhood N(L(W)) is a simplicial
prefix. For these words its boundary, denoted G(W), is computed as
follows: find the last word no later than W in the same layer whose
last bit is 0 and change that last bit to 1. To verify the rule, all
lower layers and the current layer are already covered after taking
the neighborhood (the previous layer is complete). For an upper
neighbor the earliest parent is obtained by deleting the largest
index. This parent map preserves weak lexicographic order, so the
last upper neighbor is obtained from the last usable parent by
appending the largest index. There is such a parent for every call
in the certificate. Equivalently this rule gives
F_d(R(W)) = R(G(W)) by Harper.

For a bit pattern J on the last few coordinates, the corresponding
section of L(W) is a simplicial prefix after deleting those fixed
coordinates. Write P_J(W) for its boundary word. To compute it
in the certificate, find the last word no later than W in the same
layer with ending J, then delete J. Such a word exists at each use.
Successor (written W+), and predecessor if used, are taken in the
same layer; the certificate asserts the step remains in that layer.

**Prefix invariance.** Let B be any fixed binary prefix and suppose
one of these three operations is made on a short suffix W, with its
search successful in the current suffix layer (right next to W in
the case of an adjacency). On BW the same operation has the same
answer with the prefix B retained. Within the full layer of BW, all
words with the prefix B form a contiguous block; among those words
the suffix has the same layer and lexicographic order as before.
An earlier block cannot displace a candidate already found in this
block. For a neighborhood the last bit is still the last bit of the
suffix. For a section, deleting the last bits preserves B.
Comparisons among words with common prefix B likewise reduce to
their suffixes. Complementation maps BW to the concatenation of the
two complements and reverses simplicial order. This is why a
finite suffix certificate can establish the identities below for
arbitrarily large n.

### 5.1. The critical words

Use the following eight forward suffixes of length ten, in order:

```
0101010100  0101010010  0101001100  0101001010
0100110100  0100110010  0100101100  0100101010
```

Their ranks start at 288, with offsets 0,1,3,4,10,11,13,14, and
their neighborhoods end 274 ranks later, as the fixed certificate
checks. These are critical because H(10)=274. All eight words
have weight four. Their reflected counterparts are [complement
of G(W)] in reverse order. The fixed check proves the word identity
G(complement of G(W)) = complement of W. Thus if W has rank k'
and G(W) has rank k'+H, the reflected cut has rank 2^n+1−k'−H
and its neighborhood has rank 2^n+1−k'. Both cuts are critical.

From dimension d to d+1 prepend 1 at odd target dimensions and
0 at even target dimensions to each of the eight forward words.
Use the complemented prefix for the eight reflected words.
The forward words have weight floor((d−1)/2), and every G
word has weight one greater. For clarity let A_d(r) be the sum
of binomial(d,j) for j<r. If W has weight r, prepending 1
increases its rank by A_d(r+1): within the new layer it is
in the initial block containing the first coordinate. Prepending
0 increases its rank by A_d(r): its layer first contains the
block of masks that contain the new coordinate. Both formulas
follow directly from Pascal's identity and the lengths of the
lexicographic blocks. The same holds for G(W), using r+1.
Therefore the neighborhood margin increases by binomial(d,r+1)
when prepending 1, and by binomial(d,r) when prepending 0. The
chosen parity makes either increment binomial(d,floor(d/2)),
exactly H(d+1)−H(d). The rank offsets and all pair adjacencies
within the forward and reflected lists are preserved; the lift
never interleaves blocks for words sharing the retained prefix.

The lower forward cuts precede all reflected cuts: for even n,
their cardinality is one smaller; for odd n>10, the cardinalities
agree but the forward words start with 1 and the reflected with 0.
The last reflected cut is at most G(first forward cut): this is
by cardinality when n is odd and by its earlier leading bit
when even n>10. At n=10 the ordering and endpoint are checked
directly. Thus all lower cuts used for tight rank differences
are within the first tight interval in every dimension.

### 5.2. Maps checked within the suffix

All checks below take place in words of length at most ten. All
rank count equalities are represented by equality of boundary
words, adjacency within the suffix layer, or monotone inequalities
between words with the same retained prefix. The two scripts
check the following list. Counts of sections of the proxy
simplicial cut supply candidate counts; the inequalities below
certify uniqueness for the *actual additive* cut, without assuming
the actual masks are in simplicial order.

* At each of the 16 W with Z=G(W), section 1 of Z is section 0 of W.
  With a,c the ranks of sections 0,1 of W, section 0 of Z is
  G(section 0 of W), giving F(a)=c+H. Also F(c)<=a and F(c+1)>=a,
  by word comparisons on G of section 1 and its successor.
  The first equality excludes smaller c; the last inequality excludes
  larger c. The section-1 boundary advances by one from cuts k+1 to k+3.
* In the two-bit split the candidate words W and Z have exactly the
  e-step, pairing and section equalities in §2. The checked equality
  F(s0)=c+H−s0 excludes smaller s2; the checked F(s1+1)>=s0
  excludes larger s2. The comparison F(s1)<=s0 holds, and for e=0
  the previous inequality is equality, as used in that section.
* In the three-bit split the candidate words have the exact adjacencies
  and equalities in §3. F(p)=u and F(d+1)=p follow by G on the
  corresponding section words; these equalities and opposite
  monotonicity exclude any other d. Along the first five forward
  cuts, the q,p,r,l,u relations used in §3 are word adjacencies
  or word equalities, including the increment of r by one.
* In the m-cube, the q boundary comes from the first forward word.
  Its complement is exactly the q boundary of the next-to-last
  reflected cut. Each q therefore has an exact pair q→p, or its
  reflected counterpart. For each pair the proxy's p upper section
  equals its q lower section. If the proxy q upper and lower
  counts are a,b, respectively, the checks give F(b)=p−b,
  F(a)<=b and F(a+1)=b. Thus the lower and upper monotone bounds
  force the two q upper counts uniquely. Complementation of the
  actual sum order now yields c_(q−1)=c_q for the forward q,
  since the forward proxy q word omits the last bit and the two
  forced upper counts came from complementary
  proxy boundary words and already satisfy that relationship.

These fixed identities and their prefix invariance establish all
steps of the integer proof for every n >= 10. No unverified
high-dimensional enumeration or extrapolation is used.

For the real result, [Malek's uniform rounding theorem](https://github.com/Aafimalek/novel-discoveries/tree/785f76b1/nine-separated-subset-sums/verification/uniform-harper-threshold)
and [Schubr, Theorem 1](https://doi.org/10.5281/zenodo.24803361)
give that a unit-separated positive real n-tuple with maximum below
H(n)+1 floors to a positive integer tuple with distinct subset sums
and maximum H(n). The theorem just proved excludes it.
