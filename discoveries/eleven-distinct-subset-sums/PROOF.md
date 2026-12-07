# Eleven unit-separated subset sums: the Harper endpoint is impossible

**Theorem.** If eleven positive integers have distinct subset sums, their
largest term is at least **527**. Together with Malek's rounding theorem at
the Harper threshold, the same lower bound applies to eleven positive reals
whose subset sums are at pairwise distance at least one. This proves the
eleven-variable case of the Harper-plus-one bound, not the general conjecture
or the exact eleven-variable optimum. The known integer construction with
maximum 594 remains an upper bound.

## Inputs and notation

Write the weights in strictly increasing order as x1,...,x11 and assume
the maximum is at most 526. Let P_m(s) be the first s vertices of the
m-cube, ordered by their sums using x1,...,xm. Let v_m(s) be the sum of
the last vertex of P_m(s), and let N be the closed cube neighborhood.
Use 1-based vertex ranks (P_m(0) is empty). Let F_m(s) be the minimum
size of N over all s-vertex sets of the m-cube. Harper's theorem gives
F_m(s) by taking the initial segment in cardinality-then-lexicographic
order, where sets are written as increasing coordinate lists.

Two facts will be used repeatedly. First, the neighbors of P_m(s) are
obtained in order of first discovery; for a nonempty added mask U the
new neighbors are exactly U joined with an index greater than max U.
Indeed, an upper neighbor's earliest immediate predecessor is obtained
by deleting its greatest index; U and all its lower neighbors have
already been discovered. Thus N at two consecutive nonempty prefix
lengths can be the same only when the later mask uses index m.
Second, when splitting by the highest bit, the two sections of P_m(s)
are P_(m-1)(s-c_s) and P_(m-1)(c_s); the two neighborhood sections
are N(P_(m-1)(s-c_s)) and the union of N(P_(m-1)(c_s)) with
P_(m-1)(s-c_s). All neighborhood sections discussed below are exact
sets whenever a size-bound equality is asserted. In particular, the
union in the second section is not assumed to be a sum of sizes.

## 1. Tight intervals and the three highest weights

The maximum of F_11(k)-k is 526. There are 32 critical cuts k attaining
it, beginning 674, 675, 677, 678, 684. Because distinct integer sums
are spaced by at least one, all edges have rank length at most 526.
Thus at any critical cut N(P_11(k))=P_11(k+526). The final vertex of
this neighborhood must come from the length-526 edge adding index 11
to the rank-k vertex. Consequently x11=526; each rank-k vertex omits
index 11, and the values on [k,k+526] are consecutive integers. All
32 critical ranks are within the first such interval.

Split the prefix at critical k by bit 11 into sizes (a,c). The upper
cut k+526 has bit-11 section P_10(a) by translation. Its zero section
is N(P_10(a)); N(P_10(c)) is contained in P_10(a). Therefore
a+c=k, c<=a, F_10(c)<=a and F_10(a)<=c+526. The finite check finds a
unique pair at each cut. In particular, c increases by one from
k=675 to k=677. Both endpoints omit bit 11, so rank 676 uses it, and
rank 677 creates two new neighbors, using maximum index 9. Its two new
neighbors at ranks 1202,1203 are the extensions by 10 and 11. Those
ranks are in the tight interval starting at 677, so x11-x10=1.

Thus the two extensions of any nine-coordinate mask by bit 10 or 11
are globally consecutive. For each adjacent pair of critical cuts
k,k+1 the latter vertex has maximum index 10, by the neighbor increment
of one, so the former uses neither of these bits: it omits bit 11,
and if it used bit 10 it would be followed by its bit-11 partner.
Write e=0 at a first member of a critical pair and e=1 at its second
member. In order (neither, 10 only, 11 only, both), the lower counts
(s0,s1,s2,s3) therefore have s1=s2+e. At the upper cut, the counts are
(c+526-s0,s0,s0,s1), since bit-11 sections translate those with no
bit 11 at the lower cut and the last vertex contains 11. Necessary
inequalities are F_9(s0)<=c+526-s0, F_9(s1)<=s0, F_9(s3)<=s1.
The check gives unique counts and at every first member of a pair,
F_9(s1+1)=s0. Here and below an equality to a full neighborhood is
also justified by the corresponding inclusion in the section
identity from above.

At that first member, the rank-k value is v_9(s0); the next value is
v_9(s1+1)+x10. The first value is outside N(P_9(s1)): if s1>0 it
exceeds v_9(s1)+x10, and the largest neighbor value is at most
v_9(s1)+x9. It is in N(P_9(s1+1)), hence is obtained by adding its
largest index j<=9 to the rank-(s1+1) mask. Their consecutive full
ranks give x10-xj=1, which forces j=9 and x10-x9=1. Each lower critical
vertex thus has exactly one of indices 9,10,11, being 9 for e=0 and
10 for e=1. The three singleton extensions and the three doubleton
extensions of any eight-coordinate mask each form consecutive triples.

## 2. The eight-dimensional sections and the fourth-largest weight

Split by the three top indices in order (empty,9,10,11,9+10,9+11,
10+11,9+10+11). The lower counts have the form
(p,d+1,d+e,d,r,r,r,l), where p=s0-d-1, r=s2-d, l=s3-r. The only
unfinished triple is the singleton triple ending at the cutoff.
The upper cutoff is the lower last mask with 11 added, so the upper
counts have form (u,p,p,p,d+1,d+1,d+e,r), with u=c+526-2p-d-1.
The empty section gives N(P_8(p))=P_8(u). Sections 9, 9+10 and
9+10+11 give respectively the necessary lower bounds
F_8(d+1)<=p, F_8(r)<=d+1 and F_8(l)<=r. The check finds one tuple
at each critical cut and confirms F_8(p)=u and F_8(d+1)=p.
In particular N(P_8(d+1))=P_8(p) as well.

At lower cut 678, (p,d,r,l)=(192,114,44,10); at 684 these counts
are (193,115,45,10). Rank 679 is the final singleton of its
triple. Rank 684 is v_8(116)+x9. Ranks 680–683 consist of one
no-top value v_8(193) and the consecutive three doubleton
extensions of base rank 45, so the no-top value is at 680 or 683.
The exact neighborhoods N(P_8(115))=P_8(192),
N(P_8(116))=P_8(193), and N(P_8(192))=N(P_8(193)) show
v_8(193)=v_8(116)+x8, by earliest discovery and the largest-index
rule. If it were at rank 683 then x9-x8=1; but
x11-x10=1, which would give x8+x11=x9+x10. Thus it is at
rank 680 and x9-x8=4. We now have (x8,x9,x10,x11)=(520,524,525,526).

## 3. Three count descents and the forced collision

For any known exact pair N(P_m(s))=P_m(t), after splitting by the
last index the counts must satisfy
`F_(m-1)(s-c_s)<=t-c_t` and
`max(F_(m-1)(c_s),s-c_s)<=c_t`.
When the left F bound is exact we obtain the corresponding exact
lower-dimensional neighborhood. An equality F_(m-1)(c_s)=c_t
also gives an exact upper-section neighborhood because that
neighborhood is contained in the upper section. The count replay
also enforces complement reversal c_(2^m-s)=2^(m-1)-s+c_s,
monotonicity with increments at most one, and the largest-index rule
for consecutive source ranks with the same neighborhood. These
conditions are necessary; they need not characterize realizable
subset-sum orders. We only use statements true in *all* their solutions.

* In Q8, the counts c at ranks 113,114,115 and 119,120,121,122 are
  respectively 35,35,36 and 38,38,39,39. This gives
  v_8(114)=v_7(79), v_8(115)=v_7(36)+x8,
  v_8(120)=v_7(82), v_8(121)=v_7(39)+x8 and v_8(122)=v_7(83).
  The replay gives exact Q7 neighborhoods 36->79 and 39->82.
  The largest bit of the neighbors at ranks 79 and 82 is the bit added
  to the masks at ranks 36 and 39, respectively. To see this for 79,
  v_7(79)=v_8(114)>v_7(35)+x8 because rank 114 omits bit 8,
  and all 35 bit-8 values at that cut precede it. Thus v_7(79)
  is outside N(P_7(35)). The same argument uses 38 and v_7(82).
  The corresponding Q8 value gaps are 3 (critical full ranks
  674->677 and 709->712 all translate by the same x9).
  Each is x8-xj for a largest bit j<=7. The difference x8-x7
  cannot be 1 or 2: either gives x8+x9=x7+x10 or x8+x9=x7+x11.
  Thus both have j=7 and x7=517. In particular,
  v_7(82)=v_7(39)+x7.
* In Q7, c at ranks 38,39 is 9,9 and at ranks 82,83 is 30,31.
  Therefore v_7(39)=v_6(30), and v_7(83)=v_6(31)+x7.
  Substituting into v_8(120) and v_8(122), and comparing critical
  full ranks 709 and 719 (each adds x9), gives
  v_6(31)-v_6(30)=10.
* In Q6, c at ranks 29,30,31 is 8,8,9. Thus
  v_6(30)=v_5(22) and v_6(31)=v_5(9)+x6. The exact Q5
  neighborhoods 8->21, 9->22, 21->30, 22->30 imply that
  rank 22 first enters the neighborhood at rank 9 and its largest
  index is 5. So v_5(22)=v_5(9)+x5, giving x6-x5=10.

But x10+x11-x7-x9 = 525+526-517-524 = 10. Hence the two distinct
subsets indexed by {5,10,11} and {6,7,9} have the same sum, a
contradiction. This proves the integer bound.

For reals, apply the published rounding-at-threshold statement of
Malek (also Schubr, Theorem 1): below H_n+1, coordinatewise floors
give positive integers with distinct subset sums and largest integer
H_n. For n=11 that would violate the just-proved bound. The external
rounding theorem is needed only for this corollary.

**Sources and disclosure.** [Harper, 1966](https://doi.org/10.1016/S0021-9800(66)80059-5);
[Notik, §7](https://arxiv.org/abs/2611.17360);
[Schubr, Appendix A for n=9 and Theorem 1](https://doi.org/10.5281/zenodo.24803361);
[Malek's uniform rounding proof](https://github.com/Aafimalek/novel-discoveries/tree/785f76b1/nine-separated-subset-sums/verification/uniform-harper-threshold).
Proof and code were developed and checked with OpenAI AI assistance. There
has been no external referee review. The finite count replay is not a
formalization of the written reduction.
