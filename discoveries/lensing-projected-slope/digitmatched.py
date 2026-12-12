from scipy.special import roots_hermite, logsumexp
from scipy.optimize import root_scalar
from nfw import lens
import numpy as np
from functools import lru_cache
cfg={
 'A':(.123,.091,7.48,-.85,.37,.18),
 'H luminous':(.222,1.,9.09,-1.43,.36,.50),
 'H dark':(.222,1.,9.74,-1.84,.40,.19),
 'H Tajalli':(.243,.701,9.53,-1.26,.05,.09)}
M0=[(5,.961),(5,1.8),(5,2.3)]
@lru_cache(None)
def surf(kp,ms,key,nn,scatter):
 z,R,m,g,u,v=cfg[key]
 f=np.load(f'digit-{kp}-{ms}-{z}.npz')
 x,w=roots_hermite(nn)
 C=f['c'][:,None]+np.sqrt(2)*scatter*x
 mp,gm=lens(10**f["logm"][:,None],10**C,R,z,key in ("A","H Tajalli"))
 gg=np.log(w/np.sqrt(np.pi));N=np.log(f['n']);mm=f['logm']
 return z,R,m,g,u,v,C,mp,gm,gg,N,mm
def case(kp,ms,key,cut=7,alpha=0,rho=0,nn=60,scatter=.23):
 z,R,m,g,u,v,C,mp,gm,gg,N,mm=surf(kp,ms,key,nn,scatter)
 ng=gg+N[:,None]
 if alpha:
  ng=ng+alpha*np.log(10)*C
 mask=mm>=cut-1e-7
 rr=(mp-m)/u; ss=(gm-g)/v
 L=-(rr*rr-2*rho*rr*ss+ss*ss)/(2*(1-rho*rho))
 return float(logsumexp((ng+L)[mask])-logsumexp(ng[mask]))
for h in ['H luminous','H dark','H Tajalli']:
 for cut,alpha,rho in [(7,0,0),(8,0,0),(7,2,0),(7,4,0),(7,0,-.6),(7,0,.6)]:
  m={}
  for kp,ms in M0:
   # The unreported Tajalli sensitivity row uses the z=.222 concentration trace as a proxy at z=.243.
   m[kp,ms]=(case(kp,ms,'A',cut,alpha,rho),case(kp,ms,h,cut,alpha,rho))
  print(h,cut,alpha,rho,[(k,tuple(np.round(np.array(v)-m[(5,.961)],3))) for k,v in m.items()],flush=True)
print('Convergence, selected hypotheses',flush=True)
for n in (60,100,160):
 for kp,ms in M0[:3]:print(n,kp,ms,[(s,round(case(kp,ms,s,nn=n),6)) for s in cfg],flush=True)
