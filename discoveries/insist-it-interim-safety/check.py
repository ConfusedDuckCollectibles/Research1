"""Aggregate-only checks of the public INSIST-IT outcome reporting."""
from collections import defaultdict
from fractions import Fraction as F
from math import comb
from pathlib import Path
import re
import sys

# Figure 2 shows displayed category-wise percentages (not cumulative).
P=[("10.7","9.3","8.0","12.0","10.7","8.0","41.3"),
   ("13.2","22.1","4.4","10.3","11.8","11.8","26.5")]
nT,nC=75,68
n=nT+nC
def invert(percent,total):
    p=F(percent)
    can=[k for k in range(total+1) if abs(F(100*k,total)-p)<F(1,20)]
    assert len(can)==1
    return can[0]
T,C=[[invert(p,n0) for p in dis] for dis,n0 in zip(P,(nT,nC))]
assert sum(T)==nT and sum(C)==nC
assert [sum(T[:k]) for k in (2,3,4)]+[T[6]]==[15,21,30,31]
assert [sum(C[:k]) for k in (2,3,4)]+[C[6]]==[24,27,34,18]
pooled=[a+b for a,b in zip(T,C)]
D=[F(sum(T[:k]),nT)-F(sum(C[:k]),nC) for k in range(1,7)]
assert all(x<0 for x in D)
print('Fig. 2 counts',T,C)
print('Observed risk differences across cutoffs, percentage points:',[round(float(100*x),4) for x in D])

# Conditional fixed-sample allocation benchmark. Not an inference adjusted
# for the adaptive/outcome-dependent stopping or actual allocation strata.
def statistic(x,k,side):
    d=x*n-k*nT
    if side=="less":d=max(0,-d)
    return F(d*d,k*(n-k))
def exact_scan(one,side):
    measured=max(statistic(sum(T[:i]),sum(pooled[:i]),side) for i in one)
    survived={0:1}
    k=0
    for i,c in enumerate(pooled,1):
        k+=c
        new=defaultdict(int)
        for last,weight in survived.items():
            for x in range(c+1):
                u=last+x
                if not max(0,nT-(n-k))<=u<=nT: continue
                if i in one and statistic(u,k,side)>=measured:continue
                new[u]+=weight*comb(c,x)
        survived=new
    return 1-F(survived[nT],comb(n,nT))
for side in ("less","two"):
    one=exact_scan({2},side)
    scan=exact_scan(set(range(1,7)),side)
    k=sum(pooled[:2])
    s0=statistic(T[0]+T[1],k,side)
    exact=sum(comb(k,x)*comb(n-k,nT-x)
              for x in range(max(0,nT-(n-k)),min(nT,k)+1) if statistic(x,k,side)>=s0)
    assert one==F(exact,comb(n,nT)) and scan>=one
    print(side,'fixed cutoff exact tail',round(float(one),7),'all six scanned',round(float(scan),7))

# Joint stage reconstruction: both efficacy extremes share a person, so
# excellent-recovery and death counts cannot independently fill one stage.
def envelopes(c,old,total):
    max_e,max_d=c
    newer=total-old
    return [(e,d) for e in range(max_e+1) for d in range(max_d+1)
            if e+d<=old and max_e+max_d-e-d<=newer]
def later_witness():
    # Peer-review response clarifies that the early mortality signal was at
    # ten days, not 90 days, so use the corresponding final totals.
    totals_T,totals_C=(T[0]+T[1],23),(C[0]+C[1],14)
    bounds={}
    pairs=0
    for a in envelopes(totals_T,58,nT):
        for b in envelopes(totals_C,49,nC):
            if not (a[0]*49<b[0]*58 and a[1]*49>b[1]*58):continue
            pairs+=1
            for i,label in enumerate(('excellent 90d','mortality 10d')):
                x=totals_T[i]-a[i]
                y=totals_C[i]-b[i]
                val=F(x,17)-F(y,19)
                bounds.setdefault(label,[]).append((val,a,b,x,y))
    print('Feasible joint interim assignments:',pairs)
    for label,vals in bounds.items():
        lo=min(vals); hi=max(vals)
        print(label,'later difference bounds in pp',str(lo[0]),str(hi[0]),
              round(float(100*lo[0]),5),round(float(100*hi[0]),5),
              'attaining entries (early arm, early control, later counts)',lo[1:],hi[1:])
        assert lo[0]<0<hi[0]
later_witness()

def within(p,N,tol):
    return [x for x in range(N+1) if abs(F(100*x,N)-F(p))<F(tol)]
for label,perc,tol in [('mRS 0-1',('20','35'),'0.5'),('10-day mortality',('30.7','20.6'),'0.05')]:
    print('Exact conventional rounding candidates,',label,within(perc[0],58,tol),within(perc[1],49,tol))
assert within('20',58,'0.5')==[] and within('35',49,'0.5')==[17]
assert within('30.7',58,'0.05')==within('20.6',49,'0.05')==[]
for label,perc,totals in [('mRS 0-1',('20','35'),(15,24)),('10-day mortality',('30.7','20.6'),(23,14))]:
    a,b=[within(p,N,'1.1') for p,N in zip(perc,(58,49))]
    d=[F(totals[0]-i,17)-F(totals[1]-j,19) for i in a for j in b]
    print('Illustrative 1.1pp reporting tolerance,',label,a,b,'implied later RD range',
          tuple(round(float(100*q),5) for q in (min(d),max(d))))
def missing_boundary(x,a,N,y,b,M):
    diff=[F(x+i,N)-F(y+j,M) for i in range(N-a+1) for j in range(M-b+1)]
    assert min(diff)==F(x,N)-F(y+M-b,M)
    assert max(diff)==F(x+N-a,N)-F(y,M)
    return tuple(round(float(100*q),6) for q in (min(diff),max(diff)))
print('sICH absolute bounds pp (75 vs 69)',missing_boundary(4,65,75,3,63,69))
print('mRS 0-1 absolute bounds pp',missing_boundary(15,75,75,24,68,69))
print('mortality absolute bounds pp',missing_boundary(31,75,75,18,68,69))
wins=2*sum(T[a]*C[b] for a in range(7) for b in range(a+1,7))+sum(x*y for x,y in zip(T,C))
wins_live=2*sum(T[a]*C[b] for a in range(6) for b in range(a+1,6))+sum(x*y for x,y in zip(T[:6],C[:6]))
print('probability of being better plus half ties, whole ordinal',round(wins/(2*nT*nC),6),
      ', survivor-only description',round(wins_live/(2*(nT-T[6])*(nC-C[6])),6))
if len(sys.argv)>1:
    txt=Path(sys.argv[1]).read_text()
    for pattern in (r'30/75 \(40.0%\)\s+34/68 \(50.0%\)',r'15/75 \(20.0%\)\s+24/68 \(35.3%\)',
                    r'31/75 \(41.3%\)\s+18/68 \(26.5%\)',r'4/65 \(6.2%\)\s+3/63 \(4.8%\)'):
        assert re.search(pattern,txt)
    print('Four Table 2 margins independently verified from publisher PDF text.')
if len(sys.argv)>2:
    txt=Path(sys.argv[2]).read_text()
    for pattern in (r'107 participants \(58\s+in the intervention group and 49 in the control group\)',
                    r'\(20% vs. 35%; adjusted OR 0.27',r'\(30.7% vs.\s*20.6%\)'):
        assert re.search(pattern,txt)
    print('Peer-review correspondence confirms interim rates and stated overall interim denominators.')
