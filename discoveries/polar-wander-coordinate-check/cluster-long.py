import importlib.util
from scipy.special import expit
from sklearn.cluster import DBSCAN
import numpy as np
s=importlib.util.spec_from_file_location('a','alias-audit.py');a=importlib.util.module_from_spec(s);s.loader.exec_module(a)
def ll(Y,X,w):
 b=X@w
 return (Y*b-np.logaddexp(0,b)).sum(axis=0)
def dev(Y,X):
 w=np.zeros((3,Y.shape[1]))
 llbase=ll(Y,X,w)
 for i in range(45):
  p=expit(X@w)
  g=X.T@(Y-p)
  hs=np.einsum('ni,nj,nm->mij',X,X,p*(1-p),optimize=True)+np.eye(3)[None]*1e-10
  dw=np.linalg.solve(hs,g.T[...,None]).squeeze(-1).T
  for _ in range(15):
   nw=w+dw;nl=ll(Y,X,nw);bad=nl<llbase-1e-9
   if not bad.any():break
   dw[:,bad]*=.5
  w=nw;llbase=nl
  if abs(dw).max()<1e-7:break
 pj=np.clip(Y.mean(axis=0),1e-13,1-1e-13)
 l0=(Y*np.log(pj)+(1-Y)*np.log(1-pj)).sum(axis=0)
 return 2*(llbase-l0)
for filtered in [False,True]:
 t=190
 m=a.data(t,filtered);cl=np.radians(m[['lat_x','lon_x']].to_numpy())
 y=(m.state_y>m.state_x).to_numpy()
 x,z=cl.T;X=np.stack([np.ones(len(y)),np.sin(2*x)*np.cos(z),-np.sin(2*x)*np.sin(z)],axis=1)
 val=dev(y[:,None],X)[0]
 assert abs(val-2*(a.loglik(a.fit(X,y),X,y,True)-a.loglik(a.fit(X[:,:1],y),X[:,:1],y,True)))<1e-7
 for eps in [2]:
  group=DBSCAN(eps=np.radians(eps),min_samples=3,metric='haversine').fit_predict(cl)
  g=int(group.max())+1
  group[group<0]=g+np.arange(sum(group<0))
  size=np.bincount(group)
  r=np.random.default_rng(605251)
  ex=0
  for i in range(8):
   Y=np.logical_xor(r.integers(0,2,size=(len(size),512),dtype=bool)[group],y[:,None]).astype(float)
   test=dev(Y,X);ex+=sum(test>=val)
  print(t,eps,filtered,'DBSCAN',g,'effective',round(len(y)**2/sum(size*size),2),'max',size.max(),'stat',round(val,3),'p',(ex+1)/4097,'exceed',ex,flush=True)
