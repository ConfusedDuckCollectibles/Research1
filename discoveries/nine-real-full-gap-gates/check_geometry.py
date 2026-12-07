"""Exact numeric margins used in the full-gap circle arguments."""
from fractions import Fraction as Q
from math import comb
from itertools import combinations

# Low subset-sum bridging gap bound.
savings=[]
for j in range(1,10):
    u=10-j
    r=max(1,u//2)
    num=(1<<(j-1))*comb(u,r)-1+r*(r-1)
    savings.append(Q(num,r))
assert min(savings)==Q(137,4)
# Seven heavy weights cannot have separated triple sums.
assert 3*(161-148)-6 < comb(7,3)-1
# At most six heavy weights, no interleaving of cardinality levels.
assert all(r*161<(r+1)*148 for r in range(6))
# Max low gap is < 161-137/4; min overlap of a pair of intervals > 296-161.
assert 161-Q(137,4)<2*148-161
critical=[158,159,161,162,168,169,171,172,193,194,196,197,203,204,206,207]
simplicial = [sum(1 << i for i in subset) for k in range(10)
              for subset in combinations(range(9), k)]
assert len(simplicial) == len(set(simplicial)) == 512
for k in critical:
    prefix = set(simplicial[:k])
    closed_neighborhood = prefix | {u ^ (1 << i) for u in prefix for i in range(9)}
    assert len(closed_neighborhood) == k+148
    for q in range(148,161):
        for s in range(k-(q-148),k+1):
            B=abs(513-2*s-q)
            assert 169-q <= B <= q-99 < q
# For r large coordinates on the positive side, this many opposite weights
# are forced by the signed integer difference t and the upper label 160.
for r in range(2,6):
    assert (r-1)*148>(r-2)*160
# Endpoint checks suffice for the affine in theta radius lower bounds.
for theta in (0,1):
    assert 169*Q(1,2)+theta-Q(8,2)>=Q(161,2)
    assert 169*Q(1,2)+theta-Q(7+theta,2)>=Q(161,2)
    for r in range(2,6):
        assert 169*Q(1,2)+theta-Q(9-r+r*theta,2)>=Q(161,2)
print("Exact Harper counts, packing, overlap, reflection-distance, and collision-radius bounds passed.")
print("Bridge-gap savings:", *(str(x) for x in savings))
