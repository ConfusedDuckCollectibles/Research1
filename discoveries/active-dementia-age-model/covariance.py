import numpy as np
from scipy.stats import chi2,norm,fisher_exact
from scipy.integrate import quad
from math import asin,pi
from itertools import combinations
# Coe et al. Table 3; order within each age band memory, speed, reasoning.
hr=np.array([[.688,.826,.770],[.728,.890,.896],[.973,.864,.862],[.998,.907,.934]])
lo=np.array([[.464,.557,.517],[.507,.633,.635],[.669,.594,.591],[.664,.599,.611]])
hi=np.array([[1.021,1.226,1.145],[1.047,1.251,1.263],[1.413,1.257,1.257],[1.499,1.375,1.428]])
assert (hr<1).all()
se=(np.log(hi)-np.log(lo))/(2*norm.ppf(.975))
y=np.log(hr).reshape(-1)
si=se.reshape(-1)
ages=np.repeat(np.arange(4),3)
arms=np.tile(np.arange(3),4)
X=np.c_[np.ones(12),ages,arms==1,arms==2]
def gls(V,X,y):
 L=np.linalg.cholesky(V)
 Z=np.linalg.solve(L,X)
 r=np.linalg.solve(L,y)
 W=np.linalg.inv(Z.T@Z)
 b=W@(Z.T@r)
 return b,W, b@np.linalg.solve(W,b)
def row(f,g=0):
 # Shared absolute control variance within each age, fraction f of the
 # smallest total variance in that age; global shared standardized factor g.
 V0=np.eye(12)
 for j in range(4):
  V0[3*j:3*j+3,3*j:3*j+3]=np.diag(1-f*min(se[j])**2/se[j]**2)+f*min(se[j])**2/np.outer(se[j],se[j])
 V=np.outer(si,si)*((1-g)*V0+g)
 b,W,Q=gls(V,X,y)
 g2,W2,q2=gls(V,X[:,:2],y)
 d=W[2:,2:]
 qdif=b[2:]@np.linalg.solve(d,b[2:])
 b0,W0,Q0=gls(V,X[:,:1],y)
 a2=np.sqrt(np.diag(W2))
 # Still report both two-parameter test and age term separately.
 print("fraction",f,"global",g,"p4",chi2.sf(Q,4),"p2",chi2.sf(q2,2),"p_arm",chi2.sf(qdif,2),"p_age",2*norm.sf(abs(g2[1]/a2[1])),
       "young CI",np.exp(g2[0]+np.r_[-1.96,0,1.96]*a2[0]),
       "constant CI",np.exp(b0[0]+np.r_[-1.96,0,1.96]*W0[0,0]**.5))
 if g==0:
  probs=[]; pair_probs=[[] for _ in range(3)]
  for j in range(4):
   R=V0[3*j:3*j+3,3*j:3*j+3]
   probs.append(1/8+sum(asin(R[k,l]) for k,l in combinations(range(3),2))/(4*pi))
   for i,(k,l) in enumerate(combinations(range(3),2)):
    pair_probs[i].append(1/4+asin(R[k,l])/(2*pi))
  print("Pall12",np.prod(probs),"P2arms",np.prod(pair_probs,axis=1),"max",max(np.prod(pair_probs,axis=1)))
  # One independent N(0,1) control plus conditional independent treated contrasts.
  checks=[]
  for j in range(4):
   a=f*min(se[j])**2
   fact=np.sqrt(a/(se[j]**2-a))
   checks.append(quad(lambda z:norm.pdf(z)*np.prod(norm.cdf(fact*z)),-12,12,epsabs=1e-13)[0])
  assert np.allclose(checks,probs,rtol=1e-10)
for f,g in [(0,0),(.25,0),(.5,0),(.6,0),(.8,0),(.5,.1),(.5,.2)]:
 row(f,g)
print("Observed diagnosis counts, not time-to-event estimates")
for tag,A,B in [('pooled main',(677,1530),(239,491)),('speed assignment',(223,512),(239,491)),('speed booster assignment among completers',(105,264),(92,201))]:
 a,n=A;b,m=B
 rd=a/n-b/m
 p=fisher_exact([[a,n-a],[b,m-b]],alternative='two-sided').pvalue
 print(tag,'risk difference in observed diagnoses',rd,'two sided fisher',p)
print("Booster interaction check within eligible-only randomized groups")
b=np.log([.95,.81,.91]); s=(np.log([1.15,1.,1.11])-np.log([.78,.66,.75]))/3.92
for k in [0,2]:
 print("speed compared with",k,"estimated ratio and CI",np.exp((b[1]-b[k])+np.r_[-1.96,0,1.96]*np.hypot(s[1],s[k])))
b0=np.average(b,weights=1/s**2)
W=1/np.sqrt(sum(1/s**2))
print("common booster estimate pooled 3 independent contrasts",np.exp(b0+np.r_[-1.96,0,1.96]*W), 'Qhet p',chi2.sf(sum(((b-b0)/s)**2),2))
print("Fine–Gray direct speed-booster interaction ratios:")
b=np.log([1.02,.78,1.00]); s=(np.log([1.24,.96,1.21])-np.log([.84,.63,.83]))/3.92
for k in [0,2]:
 print(np.exp((b[1]-b[k])+np.r_[-1.96,0,1.96]*np.hypot(s[1],s[k])))
from scipy.optimize import brentq
from numpy.polynomial.hermite import hermgauss
def global_signs(f,g,keep,n=72):
    h,w=hermgauss(n)
    h*=2**.5
    w/=pi**.5
    if not 0<=f<1 or not 0<=g<1:raise ValueError
    out=np.ones(n)
    for j in range(4):
      a=f*min(se[j])**2/se[j,keep]**2
      t=(np.sqrt(g)*h[:,None,None] + np.sqrt((1-g)*a)[None,None,:]*h[None,:,None])/np.sqrt((1-g)*(1-a))[None,None,:]
      out*=np.prod(norm.cdf(t),axis=2)@w
    return w@out
for g in [0,.05,.10,.15,.20,.25,.30,.40,.50]:
 a=[]
 for k in [[0,1,2],[0,1],[0,2],[1,2]]:
  p=global_signs(.5,g,k)
  assert abs(p-global_signs(.5,g,k,104))<5e-9 
  a.append(p)
 print('g',g,'all12',a[0],'max pair',max(a[1:]))
print('g to cross .05 all12',brentq(lambda g:global_signs(.5,g,[0,1,2])-.05,0,.55))
print('g to cross .05 max pair',brentq(lambda g:max(global_signs(.5,g,r) for r in [[0,1],[0,2],[1,2]])-.05,0,.55))
print('Poisson-events benchmark, not estimator:',sum(1/min(v)**2 for v in se)/239)
# These are aggregate diagnosis counts, not time-to-event estimates.
# Convolve exact four-age sign-count distributions under block independence.
for f in [0,.5]:
  probs=np.array([1.])
  for sig in se:
    R=f*min(sig)**2/np.outer(sig,sig)
    a=1/8+sum(asin(R[i,j]) for i,j in combinations(range(3),2))/(4*pi)
    probs=np.convolve(probs,[a,.5-a,.5-a,a])
  assert np.allclose(sum(probs),1)
  print('f',f,'sign tail n>=10,11,12',*[sum(probs[n:]) for n in (10,11,12)])
