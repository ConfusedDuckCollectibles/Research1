#!/usr/bin/env python3
"""Sharp trial-table bounds and exact binomial checks; no patient-level data."""
from fractions import Fraction
from math import comb, ceil, log

OBS_NEG, OBS_POS, UNCLASSIFIED = 19, 2, 31
N = OBS_NEG + OBS_POS + UNCLASSIFIED

def ci_lower_success(k, n, alpha=0.10):
    lo, hi = 0.0, 1.0
    for _ in range(70):
        p = (lo + hi)/2
        upper_tail = sum(comb(n,j)*p**j*(1-p)**(n-j) for j in range(k,n+1))
        if upper_tail > alpha:
            hi = p
        else:
            lo = p
    return (lo+hi)/2

def pct(x):
    return f'{100*float(x):.3f}%'

def census(total_events):
    # All observed positive results had an event; none of the negatives did.
    v = total_events - OBS_POS
    vals=[]
    for pos_event in range(v+1):
        for pos_nonevent in range(UNCLASSIFIED-v+1):
            pp = Fraction(OBS_POS+pos_event, OBS_POS+pos_event+pos_nonevent)
            pn = Fraction(v-pos_event, OBS_NEG+UNCLASSIFIED-pos_event-pos_nonevent)
            vals.append((pn,pp-pn))
    # Independent endpoint formulas: move all unknown events to the negatives,
    # and all the unknown non-events to the positives to minimize the difference.
    hi_neg=Fraction(v,OBS_NEG+v)
    lo_gap=Fraction(OBS_POS,OBS_POS+UNCLASSIFIED-v)-hi_neg
    assert min(x[0] for x in vals)==0
    assert max(x[0] for x in vals)==hi_neg
    assert min(x[1] for x in vals)==lo_gap
    assert max(x[1] for x in vals)==1
    return 0,hi_neg,lo_gap,1

for e in (4,5,6):
    lo,hi,min_gap,max_gap=census(e)
    print(f'{e} total events: negative fraction {pct(lo)} to {pct(hi)}; '
          f'positive minus negative {pct(min_gap)} to {pct(max_gap)}')
print('assay availability:',pct(Fraction(OBS_NEG+OBS_POS,N)))
print('observed-negative eligibility ceiling:',pct(Fraction(OBS_NEG,N)))
one_sided = 1-ci_lower_success(OBS_NEG,OBS_NEG,0.05)
assert abs(one_sided-(1-0.05**(1/OBS_NEG)))<1e-13
print('zero of 19, exact one-sided 95% upper risk:',pct(one_sided))
n_min = ceil(log(0.05)/log(0.95))
assert 0.95**n_min <= 0.05 < 0.95**(n_min-1)
print('negative patients needed with zero events for illustrative 5% upper limit:',n_min)
for k in (45,46):
    print(f'{k}/52 = {pct(k/N)}; exact one-sided 90% lower bound {pct(ci_lower_success(k,N))}')
