#!/usr/bin/env python3
"""Exact aggregate and scale sensitivity checks, no patient data."""
from fractions import Fraction as F
from itertools import product

def pct(x):return round(float(x)*100,4)
def interval(a,b): return tuple(map(pct,(a,b)))

# IRC PFS, Lancet appendix S1: counts observed by data cutoff, not fixed-time risks.
N=199,200
observed=73,135
no_event_at_last_scan=108,46
special_censor=(4+0+1+13,10+1+1+7)
assert all(n==e+c+a for n,e,c,a in zip(N,observed,no_event_at_last_scan,special_censor))
vals=[F(b,200)-F(a,199) for a,b in product(range(73,92),range(135,155))]
assert len(vals)==19*20
print('Crude cutoff contrast (% points):',pct(F(135,200)-F(73,199)),
      'reclassify special censoring:',interval(min(vals),max(vals)))

# IRC response percentages in the primary sponsor disclosure, with known arm sizes.
def counts(rounded_percent,n):
    return [a for a in range(n+1) if abs(F(100*a,n)-rounded_percent)<F(1,20)]
response=[counts(r,n)[0] for n,r in zip(N,(F(573,10),F(385,10)))]
assert response==[114,77]
assert [len(counts(r,n)) for n,r in zip(N,(F(573,10),F(385,10)))]==[1,1]

def feasible(n,r,q,was_not_treated):
    # Unknown safety status for untreated randomized people.
    ans=set()
    for tox in range(q,q+was_not_treated+1):
        for both in range(max(0,r+tox-n),min(r,tox)+1):
            table=(both,r-both,tox-both,n-r-tox+both)
            assert min(table)>=0 and sum(table)==n
            ans.add(r-both)
    assert ans==set(range(max(0,r-q-was_not_treated),min(r,n-q)+1))
    return sorted(ans)
for label,event in [('grade >=3 treatment-related',(129,66)),('grade >=3 emerging',(136,87)),
                    ('treatment-related serious',(51,18))]:
    a,b=[feasible(n,r,q,m) for n,r,q,m in zip(N,response,event,(2,8))]
    print(label,'response without recorded harm bounds', (a[0],a[-1]),(b[0],b[-1]),
          'RD pp',interval(F(a[0],199)-F(b[-1],200),F(a[-1],199)-F(b[0],200)))

# Compare literal SAP vs EORTC manual using all pairs of complete 1..7 ratings.
# These ordered profiles are possibilities, not a set of observed patients.
profiles=list(product(range(1,8),repeat=2))
def score(a,den):
    return (F(sum(a),2)-1)*100/den
assert score((7,7),6)==100 and score((7,7),3)==200
extra=set()
manual=literal=0
for baseline,followup in product(profiles,repeat=2):
    d0=score(baseline,6)-score(followup,6)
    d1=score(baseline,3)-score(followup,3)
    a=d0>=10;b=d1>=10
    assert b or not a
    manual+=a;literal+=b
    if b and not a:extra.add(d0)
assert extra=={F(25,3)}
print('All',len(profiles)**2,'ordered complete profiles: manual positive',manual,
      'literal SAP positive',literal,'changed',literal-manual)
print('Only switched standard-score decrease:',float(next(iter(extra))))
print('Example 5,5 -> 5,4:',
      float(score((5,5),6)-score((5,4),6)),
      float(score((5,5),3)-score((5,4),3)))
