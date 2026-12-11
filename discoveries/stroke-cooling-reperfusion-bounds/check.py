#!/usr/bin/env python3
"""Sharp point-data ranges from two trials; no individual records used."""
import csv
from fractions import Fraction as F
from itertools import product
from math import sqrt, erfc
from pathlib import Path
from typing import NamedTuple

class Arm(NamedTuple):
    n:int; y:int; missing:int; r:int; h:int|None
    @property
    def py(self):return F(self.y,self.n)
    @property
    def pr(self):return F(self.r,self.n)
    def fill(self,i):
        assert 0<=i<=self.missing
        return Arm(self.n,self.y+i,0,self.r,self.h)
    def overlap(self):
        a,b=max(0,self.y+self.r-self.n),min(self.y,self.r)
        # Exact integer enumeration. This is not synthetic participant data.
        return range(a,b+1)
    def var(self,coef,intersection):
        # Sample variance divided by n for the mean of Y+coef*R given a compatible table.
        m=self.py+coef*self.pr
        e2=self.py+self.pr+2*coef*F(intersection,self.n)
        return (e2-m*m)/ (self.n-1)

def ar(r):
    a=[int(r[k]) for k in ('randomized','independent_90d','missing_90d','reperfused')]
    return Arm(*a,int(r['posthoc_completed']) if r['posthoc_completed'] else None)
data=list(csv.DictReader(Path(__file__).with_name('data.csv').open()))
trials={}
for r in data:trials.setdefault(r['trial'],[]).append(ar(r))

def observed_success(A,B):
    diffs=[F(i,A.r)-F(j,B.r) for i,j in product(A.overlap(),B.overlap())]
    assert (min(diffs),max(diffs))==(F(A.overlap().start,A.r)-F(B.overlap().stop-1,B.r),
                                    F(A.overlap().stop-1,A.r)-F(B.overlap().start,B.r))
    return min(diffs),max(diffs),len(diffs)
def restricted(A,B):
    assert A.h<=A.r and B.h<=B.r
    # Each assignment simultaneously obeys both successful reperfusion and post-hoc subset sizes.
    poss=[]
    for T in A,B:
        v={j for r in T.overlap() for j in range(max(0,r-(T.r-T.h)),min(T.h,r)+1)}
        assert min(v)==max(0,T.y-(T.n-T.h)) and max(v)==min(T.h,T.y)
        poss.append(v)
    df=[F(a,A.h)-F(b,B.h) for a,b in product(*poss)]
    return min(df),max(df),len(df)
def always_bounds(A,B):
    # q is the probability of successful reperfusion under either assignment.
    qlo=max(0,A.pr+B.pr-1);qhi=min(A.pr,B.pr)
    assert 0<qlo<=qhi
    # In these data the clipping conditions hold over the whole feasible q interval.
    for T in A,B:assert 1-qlo<T.py<qlo
    ydiff=A.py-B.py
    # The most outcome-switching mass lies outside the stratum at the smallest q.
    return (ydiff-(1-qlo))/qlo,(ydiff+(1-qlo))/qlo,qlo,qhi
def fmt(*x):
    return ' '.join(f'{100*float(z):+.4f}' for z in x)
def wald(diff,var):
    s=sqrt(float(var))
    return float(diff)-1.959963984540054*s,float(diff)+1.959963984540054*s
def varbinary(T):
    return T.py*(1-T.py)/(T.n-1)

if __name__=='__main__':
    for k,(A0,B0) in trials.items():
        for i,j in product(range(A0.missing+1),range(B0.missing+1)):
            A,B=A0.fill(i),B0.fill(j)
            dy=A.py-B.py
            dr=A.pr-B.pr
            ob=observed_success(A,B)
            ab=always_bounds(A,B)
            # A recovery gain not associated with gaining binary reperfusion.
            gap=max(F(0),dy-min(A.pr,1-B.pr))
            assert dy>1-B.pr
            losing_r=max(F(0),-dr,(dy-dr)/2) # assuming entirely mediated by binary R, not assuming which way R moves
            print(k,'missing independent',i,j)
            print('  outcome and reperfusion differences:',fmt(dy,dr))
            print('  observed successful-reperfusion differences:',fmt(*ob[:2]),'tables:',ob[-1])
            print('  always-success bounds and stratum size:',fmt(*ab))
            print('  latter conditioned on monotone R in net direction:',
                  fmt(*((dy-(1-ab[-1]))/ab[-1],(dy+(1-ab[-1]))/ab[-1])))
            print('  point lower bounds: gain without gaining R, and R losses under pure binary mediation:',fmt(gap,losing_r))
            print('  complete sample 95% unadjusted RD normal interval:',fmt(*wald(dy,varbinary(A)+varbinary(B))))
            # One-sided hypotheses require a separately motivated direction or intersection-union test.
            # These two-sided, unadjusted normal envelopes only illustrate sampling scales.
            var_gap=varbinary(A)+max(B.var(-1,b) for b in B.overlap())
            var_mon=max(A.var(-1,a)+B.var(-1,b) for a,b in product(A.overlap(),B.overlap()))
            var_r_noninc=max(A.var(1,a)+B.var(1,b) for a,b in product(A.overlap(),B.overlap()))
            print('  sensitivity 95% normal envelopes: gap, contrast under R increasing or decreasing:',
                  fmt(*wald(gap,var_gap),*wald(dy-dr,var_mon),*wald(dy+dr,var_r_noninc)))
            if A.h is not None:
                z=restricted(A,B)
                print('  reported FOCUS post-hoc sample size only:',fmt(*z[:2]),'table pairs:',z[-1])
    A,B=trials['CHILL-ART'];C,D=trials['FOCUS']
    for i in range(2):
        T=A.fill(i)
        x=T.py-B.py-C.py+D.py
        print('CHILL minus FOCUS crude risk differences, missing independent',i,':',
              fmt(x,*wald(x,sum(map(varbinary,(T,B,C,D))))))
