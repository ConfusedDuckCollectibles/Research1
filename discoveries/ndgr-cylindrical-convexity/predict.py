"""Outer-radius holdout for arXiv:2612.15602 v1. Non-Bayesian likelihood point fits."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import sys, re, json
from pathlib import Path
from zipfile import ZipFile
from io import BytesIO
import numpy as np
from scipy.special import i1,k1
from scipy.optimize import least_squares
from numpy.polynomial.legendre import leggauss
from concurrent.futures import ProcessPoolExecutor
ROOT=Path('.')
CHI={}
for l in Path('nd.txt').read_text().splitlines():
 s=l.split()
 if len(s)!=5 or not re.fullmatch(r'[A-Z][A-Za-z0-9-]+',s[0]):continue
 if not (ROOT/'rot'/(s[0]+'_rotmod.dat')).is_file():continue
 try:v=list(map(float,s[1:]))
 except ValueError:continue
 if all(x>=0 for x in v):CHI[s[0]]=v
assert len(CHI)==143,len(CHI)
GLX,GLW=leggauss(10)
def transit(r,B,L):
 a=r[:-1];b=r[1:]; u=(a[:,None]+b[:,None])/2+(b-a)[:,None]/2*GLX
 bmid=(B[1:]+B[:-1])/2; bd=(B[1:]-B[:-1])/2
 S=bmid[:,None,:]+GLX[None,:,None]*bd[:,None,:]
 x=2*np.sqrt(u/L)
 basis=S/u[:,:,None]
 G1=x*i1(x)
 G2=x*k1(x)
 pref=(b-a)[:,None,None]/2*GLW[None,:,None]
 def cn(g):return np.vstack([np.zeros((1,B.shape[1])),np.cumsum((pref*g[:,:,None]*basis).sum(1),axis=0)])
 xx=2*np.sqrt(r/L);f=xx*i1(xx);g=xx*k1(xx)
 return B+.5*(f[:,None]*cn(G2)-g[:,None]*cn(G1)),f,g
def solve(one):
 key,d,frac,sg=one
 r,v,s,g,di,b=np.asarray(d).T[:6]; base=np.c_[(g*np.abs(g) if sg else g*g),di*di,b*b]
 if np.any(np.diff(r)<=0) or min(r)<=0 or min(s)<=0:return None
 full=len(r); end=full if frac==1 else max(4,min(full-2,int(np.floor(frac*full))))
 if full-end==1:return None
 ix=np.arange(end); v0=max(v[end-1],1.)
 def square(t):
  return np.where(t>1e-6,np.sqrt(np.maximum(t,1e-6)),.001+(t-1e-6)/.002)
 def fn(x):return (square(x[ix])-v[ix])/s[ix]
 def run(fun,p,lo,hi,max_n=70):
  result=least_squares(lambda u:fn(fun(u)),p,bounds=(lo,hi),ftol=1e-8,xtol=1e-7,gtol=1e-7,max_nfev=max_n)
  return float(result.fun@result.fun),fun(result.x),result.x.tolist()
 sol={}
 # Well-conditioned fixed grid in scale. Refine every apparent interior minimum by a denser local grid.
 def nd_fixed(l):
  model,g1,g2=transit(r,base,r[-1]*10**l)
  def f(p):return model[:,0]+model[:,1:]@p[:2]+v0*v0*p[2]*(g1+p[3]*g2)
  return run(f,[.5,.7,.2,-.2],[0,0,.001,-1],[10,10,1000,0])
 lg=np.linspace(0,1,17)
 vals=[nd_fixed(z) for z in lg];i=int(np.argmin([x[0] for x in vals])); selected=vals[i]
 if 0<i<len(lg)-1:
  refined=[nd_fixed(z) for z in np.linspace(lg[i-1],lg[i+1],11)[1:-1]]
  selected=min([selected]+refined,key=lambda x:x[0])
 sol['nd']=selected
 def mond(p):
  bb=base[:,0]+base[:,1:]@p
  n=np.maximum(bb,1e-10)
  R=n/(-np.expm1(-np.sqrt(n/(3702.813*r))))
  return np.where(bb>=0,R,bb)
 sol['mond']=min([run(mond,[d,b],[0,0],[10,10]) for d,b in [(.5,.7),(2,2)]],key=lambda x:x[0])
 def nfw(p):
  rs,rho=10**p[2],10**p[3]; xx=r/rs
  h=4*np.pi*4.300917270e-6*rho*rs**3*(np.log1p(xx)-xx/(1+xx))/r
  return base[:,0]+base[:,1:]@p[:2]+h
 sol['nfw']=min([run(nfw,[.5,.7,np.log10(r0),rho],[0,0,np.log10(r[0]/30),-3],[10,10,np.log10(30*r[-1]),8],100) for r0 in [r[-1]/4,r[-1],r[-1]*10] for rho in [5.5,7.]],key=lambda x:x[0])
 out={}
 for k,(val,p,par) in sol.items():
  out[k]={'train':val/end,'test':float(np.mean(((square(p[end:])-v[end:])/s[end:])**2)) if end<full else None,
   'signed_outer':float((square(p[-1])-v[-1])/s[-1]),'params':par,'edge':i in (0,len(lg)-1) if k=='nd' else None}
 return key,full,end,CHI[key],out
if __name__=='__main__':
 frac=float(sys.argv[1]); sg=bool(int(sys.argv[2])); 
 with ZipFile('used.zip') as z:
  tasks=[(k,np.loadtxt(BytesIO(z.read('sparc_database/'+k+'_rotmod.dat'))),frac,sg) for k in CHI]
 with ProcessPoolExecutor(max_workers=8) as pool:
  for q in pool.map(solve,tasks):
   if q is not None:print(json.dumps(q),flush=True)
