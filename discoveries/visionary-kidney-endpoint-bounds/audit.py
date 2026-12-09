"""Exact aggregate replay; standard-library Python 3."""
from fractions import Fraction as F
from math import comb

N, M = 259, 251
RT, RC = 240, 208   # Figure 1B's week-104 at-risk counts
# An earlier, flat part of the placebo inset curve (around week 102).
# Use the path's own start as y=0, rather than the axis below the stroke.
inset = F('0.12') * (F('427.9865') - F('322.3295')) / (F('428.4669') - F('307.2664'))
lower = F('0.104')  # conservative beneath the trace from either zero baseline
assert inset > lower

def fisher(a, b):
    k = a + b
    w = [comb(N,i)*comb(M,k-i) for i in range(max(0,k-M), min(k,N)+1)]
    obs = comb(N,a)*comb(M,b)
    assert sum(w) == comb(N+M,k)
    return F(sum(x for x in w if x <= obs), sum(w))

# Minimum survival for E observed events with RC people still at risk beyond
# the chosen time: put all allowed early censoring before the first event.
# The product then telescopes to RC/(RC+E), even with tied events.
possible = [e for e in range(M-RC+1) if F(e,RC+e) >= lower]
e_min = min(possible)
t_max = N-RT
gap = F(e_min,M)-F(t_max,N)
assert e_min == 25 and t_max == 19 and gap > 0
print(f'Fixed horizon: trace {100*float(inset):.4f}%; >= {e_min} placebo events; <= {t_max} treated even if all not at risk had events; gap >= {100*float(gap):.4f} pp.')

# Enumerate every overlap between 10 placebo people meeting the severe eGFR
# criterion and 5 starting replacement. The treated union is one person.
for overlap in range(6):
    b = 10+5-overlap
    print(f'Severe union 1 vs {b}: {100*float(F(b,M)-F(1,N)):.4f} pp; crude exact p={float(fisher(1,b)):.8f}.')

for a,b in ((0,5),(1,5),(0,4),(3,10),(1,28)):
    print(f'Counts {a} vs {b}: crude exact p={float(fisher(a,b)):.8f}.')
assert fisher(0,5)<F(1,20)<min(fisher(1,5),fisher(0,4))
assert 4*fisher(0,5)>F(1,20)
