from fractions import Fraction as F
from math import log,exp,sqrt,erfc
from scipy.stats import beta
def possible(n,r,h):
    return sorted({r-x for x in range(n+1) if min(x,r-x,h-x,n-r-h+x)>=0})
def cp(y,n,alpha=.025):
    return (0 if y==0 else beta.ppf(alpha/2,y,n-y+1),1 if y==n else beta.ppf(1-alpha/2,y+1,n-y))
for name,t,c in [
   ('any radiographic hemorrhage',35,58),('symptomatic hemorrhage',4,8),('procedural complications',11,6)]:
   T=possible(130,120,t);C=possible(128,126,c)
   assert (T[0],T[-1])==(max(0,120-t),min(120,130-t))
   assert (C[0],C[-1])==(max(0,126-c),min(126,128-c))
   L,U=min(F(a,130)-F(b,128) for a in T for b in C),max(F(a,130)-F(b,128) for a in T for b in C)
   stop=(cp(min(T),130)[0]-cp(max(C),128)[1],cp(max(T),130)[1]-cp(min(C),128)[0])
   print(name,T,C, 'raw pp',float(L*100),float(U*100),'CP envelope pp',[100*x for x in stop])
def contrast(left,right):
    v=sum((log(hi/lo)/(2*1.959963984540054))**2 for _,lo,hi in (left,right))
    x=log(left[0]/right[0]);se=sqrt(v)
    print('adjusted ratio contrast',exp(x),[exp(x+s*1.959963984540054*se) for s in (-1,1)],'p',erfc(abs(x)/(se*sqrt(2))))
contrast((1.36,1.05,1.76),(1.07,.84,1.37))
contrast((1.72,1.12,2.65),(1.16,.75,1.79))
rates=[F(70,128),F(53,133),F(66,130),F(60,128)]
d=rates[0]-rates[1]-rates[2]+rates[3]
se=sqrt(sum(float(p*(1-p)/n) for p,n in zip(rates,[128,133,130,128])))
print('crude RD contrast pp',float(100*d),[100*(float(d)+s*1.959963984540054*se) for s in (-1,1)])
print('active-arm descriptive pp',float(100*(rates[0]-rates[2])),'control-arm descriptive pp',float(100*(rates[1]-rates[3])))
