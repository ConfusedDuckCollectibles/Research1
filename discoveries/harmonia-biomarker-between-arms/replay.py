"""HARMONIA PS10-4 aggregate-only sensitivity; no patient observations are inferred."""
from fractions import Fraction as F
from itertools import product
from math import comb,log,sqrt
from scipy.stats import chi2,t,norm
def ok(p,target):
 return abs(float(p)-target)<=.00500000001
def pc(k,n,reported):
 return abs(100*F(k,n)-reported)<=F(1,2)
def pair(n,a,b):
 for q in range(max(0,a+b-n),min(a,b)+1):
  yield b-q,a-q
def pexact(x,y):
 d=x+y
 return F(1) if d==0 else min(F(1),2*sum(F(comb(d,j),2**d) for j in range(min(x,y)+1)))
def asym(x,y,cor=0):
 return 1. if x+y==0 else chi2.sf(max(0,abs(x-y)-cor)**2/(x+y),1)
def tabs(arm,limits,follow,p):
 candidates={m:[] for m in ['exact2','exact1','midp2','uncorrected','yates']}; mugs=[]
 for n in range(1,limits+1):
  for a,b in product(range(n+1),repeat=2):
   if not(pc(a,n,50) and pc(b,n,follow)): continue
   mugs.append((n,a,b))
   for x,y in pair(n,a,b):
    e=pexact(x,y)
    mid=e-F(comb(x+y,min(x,y)),2**(x+y)) if x+y and x!=y else e
    v={'exact2':e,'exact1':e/2,'midp2':mid,'uncorrected':asym(x,y),'yates':asym(x,y,1)}
    for key,q in v.items():
     if ok(q,p):candidates[key].append((n,a,b,x,y,float(q)))
 print(arm,'paired rounded margins',mugs)
 for key,result in candidates.items(): print(arm,key,result)
 return candidates
A=tabs('RIB',25,75,.04)
B=tabs('PAL',24,59,.62)
assert not A['exact2'] and len(A['yates'])==len(B['yates'])==1
def perm(ka,upA,dnA,kb,upB,dnB):
 n=ka+kb;U=upA+upB;D=dnA+dnB;z=n-U-D
 obs=F(upA-dnA,ka)-F(upB-dnB,kb);total=tail=0
 for u,d in product(range(U+1),range(D+1)):
  eq=ka-u-d
  if not 0<=eq<=z:continue
  mass=comb(U,u)*comb(D,d)*comb(z,eq)
  total+=mass
  if abs(F(u-d,ka)-F(U-D-u+d,kb))>=abs(obs):tail+=mass
 assert total==comb(n,ka)
 return float(obs),tail/total
k,a,b,x,y,_=A['yates'][0];l,c,d,w,z,_=B['yates'][0]
print('illustrative Yates-compatible between-arm permutation',perm(k,x,y,l,w,z))
ex=[F(x-y+i,25)-F(w-z+j,24) for i in range(-(25-k),26-k) for j in range(-(24-l),25-l)]
print('illustrative Yates-compatible worst missing changes',float(min(ex)),float(max(ex)))
# Recover standard errors only if p-values really came from paired t-tests of the reported means.
mA,mB=.621,.396
seA=mA/norm.isf(.04/2);seB=mB/norm.isf(.14/2)
wid=norm.ppf(.975)*sqrt(seA*seA+seB*seB)
print('same-estimand normal point benchmark:',-mA+mB,2*norm.sf(abs(mA-mB)/sqrt(seA**2+seB**2)),(-mA+mB-wid,-mA+mB+wid))
# For any possible paired n, bound SEs below and Welch degrees of freedom above.
# Doing both is conservative even if no actual pair attains both bounds.
stats=[]
for na,nb in product(range(2,26),range(2,25)):
 um=(.6215-.3955)
 se1=.6205/t.isf(.035/2,na-1); se2=.3955/t.isf(.135/2,nb-1)
 bound=2*t.sf(um/sqrt(se1*se1+se2*se2),na+nb-2)
 stats.append((bound,na,nb))
print('conservative uniform lower bound for Welch p across sizes and rounding',min(stats))
print('24-month percent as literal 1-decimal rounded fractions:',
 {arm:[(k,n) for n in range(1,limit+1) for k in range(n+1) if abs(100*F(k,n)-val)<=F(1,20)] for arm,limit,val in [('RIB',25,F('20.8')),('PAL',24,F('10.4'))]})
# Even if the within-arm p-values are ignored, enumerate every paired table
# consistent with the rounded percentages and randomized arm totals.
def all_tables(nlim,percent):
 for n in range(1,nlim+1):
  for a,b in product(range(n+1),repeat=2):
   if pc(a,n,50) and pc(b,n,percent):
    for x,y in pair(n,a,b):yield n,x,y
tests=[(perm(*aa,*bb)[1],aa,bb) for aa,bb in product(all_tables(25,75),all_tables(24,59))]
print('same-completer aggregate tables and lowest/highest exact permutation benchmarks',
 len(tests),min(tests),max(tests))
