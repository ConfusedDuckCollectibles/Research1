import ast
import numpy as np
import pandas as pd
from pathlib import Path
from scipy.special import sph_harm_y
from scipy.linalg import cho_factor,cho_solve
from scipy.optimize import minimize
SRC=Path('TPW_inversion-master')
names={"sh_design_matrix","lm_arrays","gen_spec","Y21"}
n={'np':np,'pd':pd,'sph_harm_y':sph_harm_y}
root=ast.parse((SRC/'methods.py').read_text())
code=ast.Module([c for c in root.body if isinstance(c,ast.FunctionDef) and c.name in names],[])
exec(compile(code,'methods.py','exec'),n)
def data(t,mask=False):
 a=pd.read_csv(SRC/f'obs_grids/{t}_Ma.csv');b=pd.read_csv(SRC/f'obs_grids/{t+10}_Ma.csv')
 m=a.merge(b,on='name',validate='one_to_one').dropna(subset=['state_x','state_y'])
 assert ((m.state_x==0)|(m.state_x==1)).all()
 if mask:
  c=m.in_margin_x|m.in_margin_y|m.in_basin_x|m.in_basin_y
  if t<=30:c|=m.lat_x<-60
  m=m[~c]
 return m[m.state_x!=m.state_y].copy()
def makeA(lat,lon,mx,wrong=False):
 if wrong:return n['sh_design_matrix'](lat,lon,mx)[0]
 pol=np.deg2rad(90-lat);azi=np.deg2rad(lon)
 l,m=n['lm_arrays'](mx); out=np.empty((len(lat),len(l)))
 for j in range(mx+1):
  p=sph_harm_y(j,np.arange(j+1)[None,:],pol[:,None],azi[:,None])
  out[:,j*j:j*j+j]=np.sqrt(2)*p[:,1:][:,::-1].imag
  out[:,j*j+j]=p[:,0].real
  out[:,j*j+j+1:(j+1)**2]=np.sqrt(2)*p[:,1:].real
 return out
def loglik(c,X,y,rt=False):
 w=X@c
 ll=np.sum(np.logaddexp(0,w)-y*w)
 if rt:return -ll
 dz=1/(1+np.exp(-np.clip(w,-700,700)))-y
 return ll,X.T@dz
def fit(X,y):
 z=minimize(loglik,np.zeros(X.shape[1]),args=(X,y),jac=True,method='BFGS',options={'gtol':1e-7})
 assert np.linalg.norm(z.jac)<1e-3
 return z.x
def comp(m,t):
 a,b=m.lat_x.to_numpy(),m.lon_x.to_numpy()
 y=(m.state_y>m.state_x).astype(int).to_numpy()
 c=np.cos(np.deg2rad(b));s=np.sin(np.deg2rad(b));z=np.sin(np.deg2rad(2*a))
 X=np.stack([np.ones(len(y)),z*c,-z*s],axis=-1)
 assert np.max(abs(n['Y21'](25,a,b)-(X[:,1]*np.sin(np.deg2rad(25))+X[:,2]*np.cos(np.deg2rad(25)))))<1e-12
 old=[]
 for deg in range(360):
  A=np.stack([X[:,0],n['Y21'](deg,a,b)],axis=1);bb=fit(A,y)
  if bb[1]>0:old.append((loglik(bb,A,y,True),deg))
 best=max(old)
 co=fit(X,y);h=fit(X[:,:1],y)
 theta=np.degrees(np.arctan2(co[1],co[2]))%360
 print('logistic',t,len(y),round(theta,2),round(2*(loglik(co,X,y,True)-loglik(h,X[:,:1],y,True)),3),'released grid',(best[1],2*(best[0]-loglik(h,X[:,:1],y,True))),flush=True)
 for off in (0,30):
  blocks=((b+180+off)%360//60).astype(int);score=[]
  for block in range(6):
   w=blocks==block
   if min(sum(w),sum(~w))<10:continue
   co=fit(X[~w],y[~w]);h=fit(X[~w,:1],y[~w])
   score.append((block,sum(w),round((loglik(co,X[w],y[w],True)-loglik(h,X[w,:1],y[w],True)),2)))
  print('holdout',off,score,'sum',round(sum(z[-1] for z in score),2),flush=True)
def alias(m,t,mx=45,B=256):
 a,b=m.lat_x.to_numpy(),m.lon_x.to_numpy()
 Y=(m.state_y-m.state_x).to_numpy(float)
 l,order=n['lm_arrays'](mx);ix=np.where((l==2)&(abs(order)==1))[0]
 diag=3.*l*(l+1);diag[0]=3
 # Shared null spectrum from source defaults; dense solve only for the two reported coefficients.
 R=np.random.default_rng(60123).normal(size=(len(l),B))*np.sqrt(n['gen_spec'](mx)[l,None]/(2*l[:,None]+1))
 R[ix]=0
 T=np.exp(-np.log(2)*6/(15*16))
 for wrong in (True,False):
  A=makeA(a,b,mx,wrong)
  k=np.eye(len(l))[:,ix]
  G=A.T@A+np.diag(diag)
  D=(A@cho_solve(cho_factor(G),k)).T*T
  ob=np.sum((D@Y)**2)
  null=np.sum((D@np.where(A@R>=0,1.,-1.))**2,axis=0)
  print('alias',t,wrong,len(Y),'obs',ob,'95',np.quantile(null,.95),'exceed',sum(null>=ob),'n',B,flush=True)
  # Analytic l=2,m=±1 vs independently evaluated normalized Cartesian harmonics.
  phi=np.deg2rad(b);th=np.deg2rad(90-a)
  vx=np.sin(th)*np.cos(phi);vy=np.sin(th)*np.sin(phi);vz=np.cos(th)
  target=-np.sqrt(15/(4*np.pi))*np.stack((vy*vz,vx*vz),axis=1)
  print('max geometry error',np.max(abs(A[:,ix]-target)),flush=True)
  if not wrong:assert np.max(abs(A[:,ix]-target))<3e-15
if __name__=='__main__':
 for t in [20,90,140,190]:comp(data(t),t)
 for t in [20,90,140,190]:alias(data(t),t)
