#!/usr/bin/env python3
"""Exact aggregate bounds for observed fatal-event counts in LOTIS-5."""
from fractions import Fraction as F
from itertools import product

RANDOM = (210, 210)
TREATED = (204, 197)
OLDER_RANDOM = (87, 79)
LONG = (27, 9)
LONG_OLD = (16, 2)

def sizes(n, n_treated, older):
    excluded = n - n_treated
    return range(max(0, older-excluded), min(n_treated,older)+1)

def rounded_count(n, center, step):
    """All counts rounding to center percent at the printed precision."""
    return tuple(k for k in range(n+1)
                 if center-step/2 <= 100*F(k,n) < center+step/2)

def span(rows):
    return min(rows),max(rows)

def spanfmt(b, pct=True):
    return " to ".join(f"{100*float(x):.4f}" if pct else str(x) for x in b)

age_assignment = []
w = F(sum(OLDER_RANDOM), sum(RANDOM))
for ao,bo in product(*(sizes(*a) for a in zip(RANDOM,TREATED,OLDER_RANDOM))):
    ay,by = TREATED[0]-ao,TREATED[1]-bo
    lo,co,ly,cy = F(16,ao),F(2,bo),F(11,ay),F(7,by)
    wa,wb = F(ao,TREATED[0]),F(bo,TREATED[1])
    delta_mix = (wa-wb)*((lo+co)-(ly+cy))/2
    mid = (wa+wb)/2
    crude = F(LONG[0],TREATED[0])-F(LONG[1],TREATED[1])
    assert crude == mid*(lo-co)+(1-mid)*(ly-cy)+delta_mix
    age_assignment.append((lo-co,ly-cy,w*(lo-co)+(1-w)*(ly-cy),delta_mix))
assert len(age_assignment)==98
print('Possible older treated denominators:',*(tuple(sizes(*a)) for a in zip(RANDOM,TREATED,OLDER_RANDOM)))
for label,v in zip(('Age 75+ risk difference','Age <75 risk difference',
                    'Common-age standardized risk difference',
                    'Symmetric two-bin age-composition contribution'),zip(*age_assignment)):
    print(f'{label} (percentage points): {spanfmt(span(v))}')
print('Crude long-window risk difference (percentage points):',f'{100*float(crude):.4f}')
assert all(a>0 and b>0 for a,b,_,_ in age_assignment)
assert rounded_count(TREATED[0],F('40.2'),F('.1'))==(82,)
assert rounded_count(TREATED[1],F('36.7'),F('.1'))==()

se=rounded_count(TREATED[0],F('1.5'),F('.1'))
sc=rounded_count(TREATED[1],F('3'),F('1'))
assert se==(3,) and sc==(5,6)
assert rounded_count(TREATED[1],F('3.0'),F('.1'))==(6,)
print('Short-window count possibilities at printed precision:',se,sc)
late=[]
for na,nb in product(se,sc):
    for a,b in product(range(na+1),range(nb+1)):
        if not (0<=a<=LONG_OLD[0] and 0<=na-a<=LONG[0]-LONG_OLD[0]
                and 0<=b<=LONG_OLD[1] and 0<=nb-b<=LONG[1]-LONG_OLD[1]):
            continue
        oa,ob=LONG_OLD[0]-a,LONG_OLD[1]-b
        ya,yb=LONG[0]-na-oa,LONG[1]-nb-ob
        late.append((oa-ob,ya-yb,(oa+ya)-(ob+yb)))
assert len(late)==24
for label,v in zip(('Age 75+ excess count','Age <75 excess count',
                    'Total excess count'), zip(*late)):
    print(f'Added by longer window if nested: {label}: {spanfmt(span(v),False)}')
# Without nesting, the long-only set size is long minus the overlap of short and long.
# Extend over all possible overlaps in the same treated denominators.
overlap=[]
for sa,sb in product(se,sc):
    la,lb=LONG
    for ma,mb in product(range(max(0,la+sa-TREATED[0]),min(la,sa)+1),
                         range(max(0,lb+sb-TREATED[1]),min(lb,sb)+1)):
        overlap.append((la-ma)-(lb-mb))
print('Excess events recorded in long but not short, without nesting:',
      spanfmt(span(overlap),False))
assert span(overlap)==(15,24)
