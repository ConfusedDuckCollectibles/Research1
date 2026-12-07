#!/usr/bin/env python3
"""Exact count and missing-status sensitivity for STAR-TREC; standard library."""
from itertools import product
from math import comb
from fractions import Fraction as F

# Each entry is randomized, modified-ITT, known alive/no TME at 12 mo,
# initial conversions before surveillance. See Figure 1/2 and appx 8,9,21.
data=(((40,38,31,6),(40,40,16,21)),
      ((132,125,96,21),(132,128,85,34)))

def difference(left,right):
    return left-right

def outcomes(phase):
    no, do = [], []
    for arm in phase:
        n,m,s,c=arm
        # No in-analysis censoring in II; exactly 1 per arm in III.
        missing=(n-m)+(1 if phase is data[1] else 0)
        no.append(range(s,s+missing+1))
        do.append(n)
    return no,do

def het(a,b,c,d,n1,n2):
    """Exact probability-ordered two-sided test, conditioning out common OR.

    Tables have n1 or n2 people per treatment arm. Condition on total
    successes within each phase and total successes in the long-course arm.
    """
    s1,s2,t=a+b,c+d,a+c
    def C(n,k):
        return comb(n,k) if 0<=k<=n else 0
    options=[]
    for z in range(n1+1):
        u=t-z
        wt=C(n1,z)*C(n1,s1-z)*C(n2,u)*C(n2,s2-u)
        if wt:
            options.append((z,wt))
    obs=dict(options)[a]
    # Independently check adjacent ratios from the four binomial recurrences.
    for (z,w),(zz,ww) in zip(options,options[1:]):
        assert zz==z+1
        u=t-z
        ratio=F(n1-z,z+1)*F(s1-z,n1-s1+z+1)*F(u,n2-u+1)*F(n2-s2+u,s2-u+1)
        assert w*ratio==ww
    return F(sum(w for _,w in options if w<=obs),sum(w for _,w in options))

def pp(a):return round(float(a)*100,5)

all_count=[]
for j,phase in enumerate(data,2):
    (n,m,s,x),(N,M,S,X)=phase
    # Initial conversion and subsequent salvage are disjoint categories.
    missing = 0 if j==2 else 1
    late, Late = m-s-missing-x,M-S-missing-X
    e=F(X,M)-F(x,m)
    ell=F(Late,M)-F(late,m)
    print('phase',j,'initial conversion, long/short:',x,X,
          'late salvage, long/short:',late,Late,'risk differences (pp)',pp(e),pp(ell))
    choices,den=outcomes(phase)
    r=[F(a,n)-F(b,N) for a,b in product(*choices)]
    print('phase',j,'full randomized bounds (pp)',pp(min(r)),pp(max(r)))
    all_count.append((choices,den))
(o2,_),(o3,_)=all_count
rows=[]
for a,b,c,d in product(*o2,*o3):
    rd2=F(a-b,40); rd3=F(c-d,132)
    rows.append((rd2-rd3,F(a+c-b-d,172),het(a,b,c,d,40,132)))
print('All assignments:',len(rows))
for i,key in enumerate(('additive interaction (pp)','pooled full-randomized RD (pp)','exact OR heterogeneity p')):
    lo,hi=min(r[i] for r in rows),max(r[i] for r in rows)
    print(key,(pp(lo),pp(hi)) if i<2 else (float(lo),float(hi)))
# Observed complete mITT arithmetic, plus early share of known difference.
early=F(55,168)-F(27,163)
late=F(11,168)-F(8,163)
print('aggregate early, late, total differences (pp)',*[pp(v) for v in (early,late,early+late)])
print('share of observed surgery gap occurring in initial conversions (%)',pp(early/(early+late)))

# Appendix 8 phase-II short risk-table cell reads 13, prose says 16;
# 16 reconciles with phase III (85) and main Figure 2 (101).
# Treat all three discrepant cases as additional uncertainty, not events.
contradict=[]
for a,b,c,d in product(o2[0],range(13,17),*o3):
    contradict.append((F(a-b,40)-F(c-d,132),F(a+c-b-d,172),het(a,b,c,d,40,132)))
for i,key in enumerate(('additive interaction (pp)','pooled full-randomized RD (pp)','exact OR heterogeneity p')):
    lo,hi=min(r[i] for r in contradict),max(r[i] for r in contradict)
    print('figure-label stress:',key,(pp(lo),pp(hi)) if i<2 else (float(lo),float(hi)))
