from itertools import product
from math import sqrt,log,exp,comb
from fractions import Fraction as F
from statistics import NormalDist
from scipy.optimize import brentq,linprog
from scipy.stats import fisher_exact,nchypergeom_fisher
import json

def principal(t,c):
 n=180; surviving=[]; coupling=[]
 for h1,h0 in product(range(t,t+12),range(c,c+3)):
  for z in range(3):
   k=168+z
   for e1,e0 in product(range(max(0,h1-k),min(h1,178-k)+1),range(max(0,h0-k),min(h0,170-k)+1)):
    surviving.append((F(h1-e1-h0+e0,k),h1,h0,z,e1,e0))
  # Independent Transportation LP using D,H+,H- states.
  m1=[2,h1,178-h1]; m0=[10,h0,170-h0]
  for sign in [-1,1]:
   cost=[sign*((i==1)-(j==1))*(i>0 and j>0) for i in range(3) for j in range(3)]
   a=[[int(i//3==j) for i in range(9)] for j in range(3)]+[[int(i%3==j) for i in range(9)] for j in range(3)]
   for k in range(168,171):
    b=[int(i//3>0 and i%3>0) for i in range(9)]
    fit=linprog(cost,A_eq=a+[b],b_eq=m1+m0+[k],bounds=(0,None),method='highs')
    assert fit.success and abs(fit.fun-round(fit.fun)) < 1e-8
    coupling.append(F(round(fit.fun)*sign,k))
 assert (min(x[0] for x in surviving),max(x[0] for x in surviving))==(min(coupling),max(coupling))
 return dict(cases=len(surviving),lp_cases=len(coupling),range_pp=[float(x[0]*100) for x in [min(surviving),max(surviving)]],
             death_or_halt_range_pp=[100*(t+2-c-10-2)/180,100*(t+2+11-c-10)/180],
             worst_composite_fisher=max(float(fisher_exact([[t+2+i,180-t-2-i],[c+10+j,180-c-10-j]]).pvalue) for i,j in product(range(12),range(3))),
             worst_survivors_fisher=float(fisher_exact([[t+11,178-t-11],[c,170-c]]).pvalue))

def methods(x,n,y,m,rr=1.35):
 def score_p(p,r):
  return (x+y)/p-(n-x)*r/(1-r*p)-(m-y)/(1-p)
 def mle(r):
  return brentq(lambda p:score_p(p,r),1e-12,min(1,1/r)-1e-12)
 def z(r):
  p=mle(r)
  return (x/n-r*y/m)/sqrt(r*p*(1-r*p)/n+r*r*p*(1-p)/m)
 def ll(x,n,p):return x*log(p)+(n-x)*log(1-p)
 ll0=ll(x,n,x/n)+ll(y,m,y/m)
 def lr(r):
  p=mle(r)
  return sqrt(max(0,2*(ll0-ll(x,n,r*p)-ll(y,m,p))))*(-1 if r>x*m/(n*y) else 1)
 se=sqrt(1/x-1/n+1/y-1/m); h=NormalDist().inv_cdf(.975)
 total=x+y
 lo,hi=max(0,total-m),min(total,n)
 # Conditional distribution under boundary RR=r has odds r(1-p)/(1-r*p) >= r.
 # Its left tail is decreasing in odds; thus using odds=r gives a conservative exact test.
 mass=[F(comb(n,k)*comb(m,total-k))*F(27,20)**k for k in range(lo,hi+1)]
 conservative=float(sum(mass[:x-lo+1])/sum(mass))
 assert abs(conservative-nchypergeom_fisher(M=n+m,n=n,N=total,odds=rr).cdf(x))<1e-12
 return dict(counts=[x,n,y,m],RR=x/n/(y/m),conservative_conditional_exact_p=conservative,score=[NormalDist().cdf(z(rr)),brentq(lambda r:z(r)+h,x*m/(n*y),8)],
   profile=[NormalDist().cdf(lr(rr)),brentq(lambda r:lr(r)+h,x*m/(n*y),8)],log_wald=[NormalDist().cdf((log(x*m/(n*y))-log(rr))/se),exp(log(x*m/(n*y))+h*se)])

def main():
 print(json.dumps({'HALT':principal(27,48),'grade3_4':principal(1,15),
  'relative_1_35': [methods(13,174,19,180)] + [methods(13+k,180,19,180) for k in range(7)]},indent=2))
if __name__=='__main__':main()
