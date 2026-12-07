# Additional Harper cuts for cap 154 (not a new bound)

For a sorted nine-weight candidate with M<154, let h(k)=F9(k)−k. For cuts with h(k)>=145, the preceding full-range gap proof still connects base slabs whenever q>=h(k): if seven weights are at least 145, their 35 triple sums fit in span <3(154−145)−6=21, impossible. The min heavy-fibre counts for h=1..5 are unchanged at q=145, cardinality layers do not interleave, and overlap width 2W−M exceeds M−137/4. The positive-side integer-label error E in the three cases is <8, <7+theta, or <9−r+r theta; hence E−theta<8 and E−2theta<8. The zero integer-difference case has a much wider midpoint radius.

For a crossing edge from s to s+q, the reflected rank distance B=abs(513−2s−q). When q+B>=162 and q−B>=8, both centers are within each other's ranked window in the needed direction, delta lies in [B/2,(B+W−q)/2], and in the positive-label-difference case:
- R+delta > (q+B+2theta−E)/2 >= 77 > M/2;
- R−delta > (q−B+theta−E)/2 >= 0.
Consequently the same floor-gap contradiction gives q<=d+143 for every edge crossing those cuts, even when their neighborhood increase is only 145–147.

For the top half-open window of q=L−k, use B=abs(513−2k−q) and the reflected shift in [0,M−q]. If q+B>=162 and 2q−B>=161, then R+delta > (M−t+q+B−8)/2 >=77 and R−delta > (2q−B−t−8)/2 >=0 because t<=153. This yields the same cap q<=152 and wrap/gap bounds 154−q. In the selected list B<q also holds in the top case by the long-edge test at s=k. Code `cuts154.py` exhausts the small integer inequalities, finding 47 total cuts instead of 16, 31 additional. This is a sound extra reduction, not a complete M<154 exclusion.

## Fast propagation without enumerating profiles for extra cuts

For addition edge u->v of bit d write g=d+143. For any cut (k,h), if rank(u)<=k, then rank(v)<=max(k+h−1,rank(u)+g). Conversely if rank(v)>=k+h, then rank(u)>=min(k+1,rank(v)−g), even when it isn't known whether rank(u)<=k. Thus precompute U_d(r)=min_{k>=r} max(k+h−1,r+g) and L_d(t)=max_{k+h<=t} min(k+1,t−g). Given a certified upper rank H for u and lower rank J for v, tighten upper rank of v by U_d(H) and lower rank of u by L_d(J). These are 9 vector operations on cube edges per fixed-point iteration, no enumeration of additional cut states. The equivalent factored forms take the min of k+h−1 or the max of k+1 before applying the one-dimensional max/min. These inequalities are necessary conditions; the full lower bound needs the independent exhaustive replay.
