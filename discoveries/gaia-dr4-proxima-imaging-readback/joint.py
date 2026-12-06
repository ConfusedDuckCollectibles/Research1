import numpy as np
from scipy.optimize import differential_evolution,minimize
from scipy.stats import norm
from math import sqrt
# All stacked image peak picks are conditional inputs; rho is not a confidence bound.
sp=np.array([[57406,.08,870,3.7],[57830,100.82,809,1.2],[58222,157.13,1104,2.2],[58227,158.19,1068,3.4],[58244,159.36,1092,5.9],[58257,160.83,1087,1.2],[58288,164.47,1079,4.1],[58588,218.67,802,1.6],[58621,225.13,767,3.1]])
dates=2000+(sp[:,0]-51544.5)/365.25
obs=sp[:,2,None]/1000*np.c_[np.sin(np.deg2rad(sp[:,1])),np.cos(np.deg2rad(sp[:,1]))]
def osc(d,p,e,ph):
 M=2*np.pi*(d/p+ph)
 E=M.copy()
 for i in range(11):E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
 return np.c_[np.cos(E)-e,np.sqrt(1-e*e)*np.sin(E)]
def xy(xy,u):
 n=len(u)
 return np.c_[xy[:,0,None]*u,xy[:,1,None]*u]
def read(which,noise,annual=True,clip=None):
 data=np.loadtxt(which)
 if clip is not None:data=data[abs(data[:,5])<clip]
 id,t,ue,un,err,res,y=data.T
 u=np.c_[ue,un]
 t=t-2017.5
 group=np.cumsum(np.r_[True,np.diff(t)*365.25*24>.30])
 w=1/(err**2+(0 if noise else .1**2))
 # For alpha-iid within a transit, exact GLS joint likelihood for these rows is
 # equivalent up to constants to weighted transit means if design columns are constant per transit.
 # Angle and time differ at <0.01 deg and <0.3 min scale.
 n=group.max()+1
 binn=lambda z:np.bincount(group,weights=z,minlength=n)[1:]
 t=u*0+t[:,None]
 s=binn(w)
 trans=lambda x:binn(w*x)/s
 weights=1/np.sqrt(1/s+(noise/1000)**2)
 t=trans(t[:,0]);u=np.c_[trans(u[:,0]),trans(u[:,1])];y=trans(y)
 D=np.c_[u,u*t[:,None]]
 if annual:D=np.c_[D,u*np.cos(2*np.pi*t[:,None]),u*np.sin(2*np.pi*t[:,None])]
 B=np.linalg.qr(D*weights[:,None],mode='reduced')[0]
 P=lambda M:M-B@(B.T@M)
 y=P(y*weights)
 return t,u,y,weights,P,D
def setup(mi,extra):
 di=dates[mi]-2017.5
 oi=obs[mi].reshape(-1)
 w=(sp[mi,3]/.04).repeat(2)/extra
 yi=oi*w
 eye=np.tile(np.eye(2),(len(di),1))
 X=lambda a:xy(osc(di,*a).repeat(2,axis=0),eye)*w[:,None]
 return X,yi
def by_min(X,z):
 C=np.linalg.lstsq(X,z,rcond=None)[0]
 r=z-X@C
 return r@r,C
for which in ['complete-projections.tsv','monotone-projections.tsv']:
 for noise in [0,100]:
  for extra in [1,2]:
   t,u,yg,w,P,D=read(which,noise)
   yt=yg@yg
   G=lambda a: P(xy(osc(t,*a),u)*w[:,None])
   X,y=setup(np.arange(len(sp))!=1,extra)
   def fit(q,ref=0):
      a=q[:3];s=q[3] if len(q)>3 else ref
      x=X(a);g=-s*G(a)
      ss,cc=by_min(np.r_[x,g],np.r_[y,yg])
      r=y-x@cc;k=yg-g@cc
      return (r@r,k@k-yt,cc)
   for kind,limits in [('image-only',((3,8),(0,.55),(-.5,.5))),('joint physical',((3,8),(0,.55),(-.5,.5),(.0,.35))),('joint >=2 Earth',((3,8),(0,.55),(-.5,.5),(.049,.35))),('joint signed',((3,8),(0,.55),(-.5,.5),(-.35,.35)))]:
       fn=lambda p:sum(fit(p)[:2])
       L=differential_evolution(fn,limits,seed=1453,popsize=12,maxiter=160,tol=1e-9)
       print(which,noise,'image error factor',extra,kind,np.round(L.x,6),np.round(fit(L.x)[:2],6),flush=True)
