# Circular-gap constraints all the way to 161

Let $1\le x_1<\cdots <x_9=M<161$ have all labeled subset sums pairwise at least one apart, and write $v_1<\cdots <v_{512}$ for those sums. The [integer optimum is 161](https://doi.org/10.1090/S0025-5718-02-01460-6), so every list of nine positive integer labels with largest at most 160 has a collision. The following strengthens [Schubr, Edition 2, §§4–5](https://doi.org/10.5281/zenodo.24803361): its circular-gap reductions now apply throughout the remaining range, not just below 152. This is a necessary-condition theorem, not an exclusion of the full range.

The critical ranks are
$$
\mathcal K=\{158,159,161,162,168,169,171,172,193,194,196,197,203,204,206,207\}.
$$
Harper's cube isoperimetric theorem gives at least $k+148$ vertices in the closed cube-neighborhood of the first $k$ subset sums for each $k\in\mathcal K$. Its minimizing prefix orders masks first by size and then lexicographically by their increasing coordinate lists; the exact counts are reproduced by the geometry checker.

## Two bounds

1. **Maximal gaps in low sums.** Let $S=\sum_{i<j}x_i$ and $u=10-j$. Make every sum formed by an arbitrary subset of the first $j-1$ coordinates and exactly $r$ of the final $u$. They give $2^{j-1}\binom{u}{r}$ separated points. The total span is at most $r(M-x_j)-r(r-1)+S$: successive coordinates differ at least one, so the minimum $r$-tail sum is at least $r x_j+r(r-1)/2$, and the maximum is at most $rM-r(r-1)/2$. Thus
$$
x_j-S\le  M-\frac{2^{j-1}\binom{u}{r}-1+r(r-1)+(r-1)S}{r}.
$$
Take $r=\max(1,\lfloor  u/2\rfloor)$; the smallest guaranteed saving in the fraction is $137/4$. When adding a positive weight to a sorted subset-sum list, the greatest gap in the union of the old list and its translate is at most the greater of the old maximal gap and the gap between their ranges. This also holds if their ranges overlap, since within either range a new gap is contained in an old one. Induction shows every nonempty initial-coordinate list of subset sums has maximum gap at most $M-137/4$.
2. **At most six coordinates can be at least 148.** Otherwise any seven such coordinates would yield 35 triple sums in a span at most $3(M-148)-6<33$. Separation requires span at least 34.

## Long edges through a critical cut

Consider an edge adding coordinate $d$ from rank $s\le k$ to rank $s+q\ge k+148$, where $k\in\mathcal K$. Put $W=x_d$, $t=\lfloor  W\rfloor$, $\theta=W-t$. Immediately $148\le q\le W$ and $d\ge 4$. The powerset masks corresponding to ranks $[s,s+q)$ project, by deleting $d$, bijectively to masks on the other eight coordinates whose sums lie in the open interval $(v_s-W,v_s+W)$. A projected sum below $v_s$ is lifted by adding $W$. The endpoints cannot occur as base sums because they would duplicate the start rank or the end rank: the former is already a mask omitting $d$, the latter contains $d$. The projection gives $q$ original points around a circle of circumference $W$, whose gaps are precisely the consecutive gaps from the edge start to its end.

### The projected slab is connected

Call the $h=9-d\le 5$ higher coordinates heavy, and fix their mask while varying the $d-1$ low coordinates. A nonempty low fiber is connected: move toward a target by adding or deleting only coordinates where they differ. If an addition and a deletion are both blocked at opposite boundaries, their two weights would sum to at least the width $2W$, which they cannot do; if only one type remains, move monotonically to the target. With no low coordinates the fiber is one vertex.

Occupied heavy masks are an interval in their own subset-sum order. In fact a shifted low interval admits a low sum precisely when it meets the closed range of low sums, since its width exceeds the maximum low gap and the endpoints of the range are themselves sums. Use intersection with the open interval for the slab. The heavy order is layered by cardinality, since the heavy weights are between 148 and 161. Its occupied interval contains at least $\lceil 148/2^{d-1}\rceil$ masks. For $h=1,2,3,4,5$ these thresholds are $2,3,5,10,19$, respectively. All such intervals induce connected cube graphs: [check_intervals.py](check_intervals.py) enumerates orderings consistent with singleton order, pair dominance where needed, and complement reversal; [check_ideals.py](check_ideals.py) independently enumerates allowed initial and final dominance ideals in the endpoint cardinality levels. For $h=0$ there is a single fiber.

If two occupied heavy masks are adjacent, their low intervals overlap in an interval of width at least $2W-M > M-137/4$. As both intervals meet the low-sum range, their overlap meets it as well. If the overlap contains an endpoint it contains a low sum; if it is strictly inside the range its width exceeds the maximal gap. Thus the two fibers have a low mask in common and are connected by a heavy-coordinate edge. This proves connectivity of the projected slab.

### Additive circle labels cannot be injective

If the sum of the floors of the $q$ circular gaps were at least $t$, insert $t-q$ points keeping all gaps at least one. The available insertions in a gap $g$ are $\lfloor g\rfloor-1$, so this is possible. On a circle of $t$ points and circumference $t+\theta$, any oriented arc terminating at two of these points crosses exactly the floor of its length in gaps: the total excess over unit gaps is $\theta<1$. This applies also between original points. Inserting a low coordinate advances by $\lfloor x_i\rfloor$ positions; inserting a heavy coordinate advances by $\lfloor x_i-W\rfloor$ positions modulo $t$. Connectivity therefore makes the additive labels injective modulo $t$ on the base slab, with integer labels
$$
b_d=t,qquad b_i=\lfloor  x_i\rfloor (i<d),qquad
b_i=t+\lfloor  x_i-W\rfloor\quad(i>d).
$$
They are positive and bounded by 160. Complementation of base masks gives the same injectivity on the reflected slab.

By the integer optimum there is an integer subset-sum collision. Cancel common bits, and remove bit $d$ if present. The two surviving disjoint base masks $E,F$ are distinct (only bit $d$ cannot cause a collision) and have integer difference $0$ or $\pm  t$. Write $D=x(E)-x(F)$ for their real difference. Each coordinate's error $x_i-b_i$ is nonnegative and is below $1$ for low and $1+\theta$ for heavy.

If the integer difference is zero, $|D|<8+h\theta\le 13$. Otherwise interchange masks if necessary so it is $+t$. Then $D>0$ and the upward error $D-t$ is bounded by the sum of errors on $E$. If $E$ contains no heavy coordinates this sum is $<8$. If it contains one, either $F$ is nonempty so $|E|\le 7$, or $F$ is empty and $E$ must be a singleton (its heavy label alone is at least $t$); in both cases the sum is $<7+\theta$. If $E$ contains $r\ge 2$ heavy coordinates, $b(F)\ge (r-1)t$. Since $(r-1)148>(r-2)160$ for $2\le r\le 5$, $F$ needs at least $r-1$ coordinates. Thus $|E|\le 9-r$ and its error is $<9-r+r\theta$.

The slab centers are $y=v_s$ and $y'=\sum_{i\ne d}x_i-y=v_{513-s-q}$. The rank separation $B=|513-2s-q|$ satisfies $169-q\le  B\le  q-99$, by the displayed critical ranks and $k-(q-148)\le s\le  k$. Both centers start $q$-gap intervals of length $W$. Since $B<q$, the earlier interval contains the later center, and its total excess over unit gaps is $W-q$, so $\delta =|y-y'|/2$ lies between $(169-q)/2$ and $(W-99)/2<31$. An open radius $R=W-|D|/2$ about either center suffices for the midpoint to put both masks in that slab. The integer-zero case gives $R>141$. In the other case $R>\delta $, and the last error estimates give
$$
R+\delta >169/2+\theta+(t-q)/2-\tfrac12(\text{error bound}) \ge 161/2.
$$
For zero, one, or $r\ge 2$ heavy bits on $E$ the lower margins before adding $(t-q)/2$ are $80.5+\theta$, $81+\theta/2$, or $80+r/2+(1-r/2)\theta\ge 81$, respectively. The overlapping midpoint intervals therefore cover all points within $M/2$ of the midpoint of the two centers.

By adding a common subset of unused base coordinates to $E,F$, move their midpoint into this band: take the nearer of two successive partial sums of the unused coordinates that bracket half their total. The maximum step is at most $M$. The real difference and the integer congruence are unchanged, so some slab contains two different masks with the same additive label, a contradiction.

**Conclusion:** the sum of the floors of the gaps is below $t$, hence $q\le t-1$. In particular under any integer cap $153\le T\le 161$ with $M<T$, the edge length in ranks satisfies $q\le  d+T-11$.

## The top-coordinate half-open slab

Fix $k\in\mathcal K$, $y=v_k$, and take $L$ maximal with $v_L\le y+M$, writing $q=L-k$. Every neighbor of the first $k$ ranks lies below that threshold, so $q\ge 148$. Deleting the top bit projects ranks $k+1,\ldots ,L$ to the base masks in $(y-M,y+M]$. The circular interval has ordinary gaps and the wrap gap $M-v_L+v_{k+1}$, all at least one. Its base slab is connected by the low addition/deletion argument since all eight base weights are less than $M$. If the sum of gap floors is at least $t=\lfloor M\rfloor$, insert points and label as above, with base labels $\lfloor x_i\rfloor$ and label $t$ on the top bit. A collision gives $|D|<t+8$. Here and below take an integer cap $153\le T\le161$ with $M<T$.

Now $y'=S-y$ with $S=\sum_{i<9}x_i$. The actual reflected start $\widetilde  y=S+M-v_L=v_{513-L}$ satisfies $0\le \widetilde  y-y'\le M-q$ and begins a $q$-gap interval of length at most $M$, by reflection. The same rank formula for $s=k$ gives $169-q\le  B\le  q-99$. Hence $2\delta =|y-y'|\ge 169-M$ and $2\delta \le 2M-q-99<75$. Again $R=M-|D|/2>\delta $ and $R+\delta >(169+M-t)/2-4\ge80.5$, giving the translated collision and the contradiction. Therefore $q\le t-1\le T-2$. With $q-1$ other gap floors at least one, every circular gap is strictly below $t-q+1\le T-q$. The ordinary gap from $v_k$ to $v_{k+1}$ is also bounded by the wrap gap.

Consequently all sub-161 solutions obey these finite rank restrictions with $e=L-k-148\le 11$. If the rank-$k$ mask omits the top bit, adding that bit gives exactly rank $L$. If it contains the top bit and $e=T-150$, rank $L=k+T-2$ is not a neighbor of the rank-$k$ prefix: the maximum rank span of a non-top edge is $T-3$, and a top edge reaching $L$ would have to start at rank $k$. These are analytic reductions only. Excluding every resulting profile for the full cap $161$ remains a separate task.

## What this does and does not improve

If nine weights beat the integer optimum of 161, the restrictions above apply at every critical cut. This removes the old cap of 152 from the circular-gap part of the proof strategy, so the whole remaining range can be attacked with the same kind of rank constraints. It does **not** exclude all of their solutions or move the established lower bound of 152.

## Reproduction and attribution

Run `python check_geometry.py`, `python check_intervals.py`, and `python check_ideals.py h` for $h=1,\ldots ,5$ using standard Python. See [outputs](geometry-results.txt). The starting circular-label framework, critical cuts, and original 152 bound are from [Schubr, Edition 2](https://doi.org/10.5281/zenodo.24803361); see [Notik](https://arxiv.org/abs/2611.17360) for the real problem and exact results through eight. The new ingredients are the bundled tail-sum bound on gaps, the proof of at most six heavy weights, and the one-sided collision error bound. Independent AI-assisted extension, not externally peer reviewed.
