"""Reconstruct published Figure 2 odds; no original simulations used."""
from pathlib import Path
from itertools import combinations
import numpy as np
from scipy.special import beta,hyp2f1,logsumexp
from scipy.optimize import brentq
from scipy.integrate import quad
from numpy.polynomial.legendre import leggauss
raw=[l.split() for l in Path('factors.tsv').read_text().splitlines()]
IDs=np.array([a[0] for a in raw])
R=np.array([list(map(float,a[-2:])) for a in raw])
r=np.sqrt(R.prod(axis=1));rho=.311790
a,w=leggauss(256);X=(a+1)/2;w/=2
def score(r=r,rho=rho):
 r=np.asarray(r)
 q=np.sum(np.log1p(X[:,None]*(r-1)),axis=1)-len(r)*np.log1p(X*(rho-1))
 L=logsumexp(q+np.log(w))
 return L,L-np.sum(np.log(r/rho))
def detail(r=r,rho=rho):
 B=score(r,rho)
 def logf(x):return np.sum(np.log1p(x*(r-1)))-len(r)*np.log1p(x*(rho-1))
 Z=np.exp(B[0])
 def pdf(x):return np.exp(logf(x))/Z
 def cdf(y):return quad(pdf,0,y,epsabs=1e-11)[0]
 q=np.array([brentq(lambda x:cdf(x)-p,0,1) for p in [.16,.5,.84]])
 f=q*rho/(1-q+q*rho)
 return B,q,f,1-cdf(.5)
def bernstein(r,rho):
 u=np.asarray(r)/rho
 z=np.array([1.])
 for a0 in u:z=np.convolve(z,[1.,a0])
 n=len(u);k=np.arange(n+1)
 j=beta(k+1,n-k+1)/rho*hyp2f1(2,k+1,n+2,1-1/rho)
 L=np.log(np.dot(z,j))
 return L,L-np.log(u).sum()
def worst(r,rho,k):
 s=np.argsort(r)
 return (score(r[s[:-k]],rho)[0],score(r[s[k:]],rho)[1])
print('full',detail())
print('independent positive Bernstein expansion',bernstein(r,rho))
assert np.allclose(bernstein(r,rho),score(r,rho),atol=1e-10)
for typ in [0,1]:
 print('log BF numerical rectangle from two endpoint readings for target',typ,sorted([score(R.min(axis=1),rho)[typ],score(R.max(axis=1),rho)[typ]]))
ix=np.argsort(r)
for k in range(1,7):
 W=worst(r,rho,k)
 if k<=3:
  scores=np.array([score(np.delete(r,j)) for j in combinations(range(len(r)),k)])
  assert np.allclose(scores.min(axis=0),W)
 print('worst drop',k,W,IDs[ix[-k:]].tolist(),IDs[ix[:k]].tolist())
print('drop known BH1 BH2 BH3',detail(r[~np.isin(IDs,['BH1','BH2','BH3'])]))
# Vary relative detectability holding detected-domain Bayes factors u_j fixed.
u=r/rho
for rr in [.2,.31,.5,.75,1.,1.4]:
 print('relative detectability',rr,'fixed detected-domain ratios',detail(rr*u,rr))
B=np.array(score())
LOO=np.array([score(np.delete(r,i)) for i in range(len(r))])
print('LOO sum log predictive density advantage over each pure channel',np.sum(B-LOO,axis=0))
def majority(rho):
 r0=r/rho0*rho
 q=np.sum(np.log1p(X[:,None]*(r0-1)),axis=1)-len(r0)*np.log1p(X*(rho-1))
 v=np.exp(q-max(q))*w
 # Solve using exact half-interval quadrature rather than mask.
 y=X/2
 ll=np.sum(np.log1p(y[:,None]*(r0-1)),axis=1)-len(r0)*np.log1p(y*(rho-1))
 return 1-.5*np.dot(np.exp(ll-max(q)),w)/v.sum()
rho0=rho
rho_flip=brentq(lambda k:majority(k)-.5,.3,1.5)
print('equal-probability intrinsic majority threshold relative detectability',rho_flip)
assert abs(majority(rho)-detail()[3])<1e-8
for lev in [.68,.84,.95]:
 print('relative detection ratio for majority posterior probability',lev,brentq(lambda k:majority(k)-lev,.01,2))
print('conditional hypothetical addition of completely unconstrained objects')
f=X*rho/(1-X+rho*X)
q=np.sum(np.log1p(X[:,None]*(r-1)),axis=1)-len(r)*np.log1p(X*(rho-1))
logs=np.log(w); end=np.log(r/rho).sum()
for k in [1,2,3]:
 print('  worst added',k,'ln BF',logsumexp(q+logs+k*np.log1p(-f)),logsumexp(q+logs+k*np.log(f))-end)
