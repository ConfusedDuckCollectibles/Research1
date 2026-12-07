"""Sharp finite-sample diagnostic margins for ECTOP-2002 (not clinical advice)."""
from fractions import Fraction as F
from math import log,exp,sqrt
from itertools import product
N2=N3=200
T3,A3=69,62
T2,A2=73,57
pathC,isolated=43,7
rec3,rec2=12,14
composite=61
# N0 means negative for every field dissected; isolated neck disease is
# included in N+ in 3FL but not when the neck field was not dissected.
N0_3,N0_2=99,106
def state(N,T,A,U):
    B=T+A-U
    return (N-U,T-B,A-B,B)
C3=state(N3,T3,A3,N3-N0_3-isolated)
C2=state(N2,T2,A2,N2-N0_2)
overlap=pathC+rec3+rec2-composite
r3=rec3-overlap
assert overlap==8 and r3==4
print('Regional strata N3, N2 (neither, chest only, abdomen only, both):',C3,C2)
def recover_or(n,marker,case,printed):
    eligible=[]
    for j in range(1,case):
        aa,bb,cc,dd=j,marker-j,case-j,n-marker-case+j
        if min(aa,bb,cc,dd)<=0:continue
        val=F(aa*dd,bb*cc)
        if abs(val-printed)<F(1,200):
            se=sqrt(sum(1/x for x in (aa,bb,cc,dd)))
            eligible.append((j,val,(exp(log(val)-1.96*se),exp(log(val)+1.96*se))))
    assert len(eligible)==1
    return eligible[0]
T,I_T,ciT=recover_or(400,T3+T2,composite,F(373,100))
A,I_A,ciA=recover_or(400,A3+A2,composite,F(196,100))
print('Pooled composite positives with chest/abdomen:',T,A)
print('Wald checks unadjusted:',float(I_T),tuple(round(x,4) for x in ciT),float(I_A),tuple(round(x,4) for x in ciA))
def comp4(n):
    for a in range(n+1):
        for b in range(n-a+1):
            for c in range(n-a-b+1):
                yield (a,b,c,n-a-b-c)
def reg(x):return (x[1]+x[3],x[2]+x[3])
by_margin={}
for w in comp4(rec2):
    if not any(x>y for x,y in zip(w,C2)):by_margin.setdefault(reg(w),[]).append(w)
ct=0
feas={}
for v in comp4(pathC-isolated):
    _,a,b,c=v
    # comp4 first coordinate represents slack; preserving the exact nonisolated total fixes it at 0.
    if v[0]:continue
    p=(isolated,a,b,c)
    if any(x>y for x,y in zip(p,C3)):continue
    for r in comp4(r3):
        if any(x+y>z for x,y,z in zip(p,r,C3)):continue
        t0,a0=reg(tuple(x+y for x,y in zip(p,r)))
        for w in by_margin.get((T-t0,A-a0),()):
            ct+=1
            feas.setdefault(p,(r,w))
print('Distinct feasible regional pathology tables:',len(feas),'joint tables:',ct)
assert feas
frac=lambda q,n:float(F(q,n))*100
def odds(k,m):
    return float(F(k*(N3-m-pathC+k),(m-k)*(pathC-k)))
for title,mask,m in [('Thoracic',(0,1,0,1),T3),('Abdominal',(0,0,1,1),A3),
                     ('Either field',(0,1,1,1),sum(C3[1:]))]:
    def j(p):return sum(a*b for a,b in zip(p,mask))
    lo=min(feas,key=j); hi=max(feas,key=j); x=j(lo); y=j(hi)
    print(title,'TP',x,y,'PPV (%)',frac(x,m),frac(y,m),'sensitivity (%)',frac(x,pathC),frac(y,pathC),
          'risk if marker negative (%)',frac(pathC-y,N3-m),frac(pathC-x,N3-m),'OR',odds(x,m),odds(y,m))
    print('  minimum',lo,*feas[lo],'maximum',hi,*feas[hi])
print('Salvage-only policy risk-difference ceiling (pp), fixed observed recipients:',frac(8,200))
