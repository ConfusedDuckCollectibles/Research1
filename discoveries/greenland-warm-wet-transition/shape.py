import numpy as np
from scipy.stats import rankdata
from nc import NC
g=NC('main_data/fig3_data_wwe.nc')
t=g.get('year');n=len(t);T=t-t.mean(); ones=np.ones(n)
rng=np.random.default_rng(46357)
def fits(y,test=np.array([],dtype=int)):
 learn=~np.isin(np.arange(n),test)
 def fit(X):
  X=np.array(X).T; b=np.linalg.lstsq(X[learn],y[learn],rcond=None)[0]
  z=y-X@b
  return z,z[learn]@z[learn]
 a=fit([ones,T]); q=fit([ones,T,T*T])
 def scan(mode):
  return min((v[1],c,v[0]) for c in t[9:-10] if ((t[learn]<=c).sum()>=7 and (t[learn]>c).sum()>=7) for v in [fit([ones,t>c] if mode==0 else [ones,T,t>c] if mode==1 else [ones,T,np.maximum(0,t-c)])])
 cs=[scan(i) for i in range(3)]
 return [a[0],q[0]]+[v[2] for v in cs], np.array([a[1],q[1]]+[v[0] for v in cs]),[v[1] for v in cs]
for name in ['WWE','WDE']:
 y=g.get(name)
 e,s,cut=fits(y); k=np.argmax(abs(np.cumsum(2*rankdata(e[0])-(n+1))))
 print(name,'SSE ratio',s/s[0],'cuts',cut,'detrended Pettitt year',t[k],'resid lag1',np.corrcoef(e[0][1:],e[0][:-1])[0,1])
 for size in (3,5,9):
  v=np.zeros(5)
  for i in range(0,n,size):
   j=np.arange(i,min(i+size,n));er,_,_=fits(y,j); v+=np.sum(np.array(er)[:,j]**2,axis=1)
  print('CV',size,np.sqrt(v/n))
 # Fit residualized step and hinge for a global search against smooth linear trend.
 X=np.stack([ones,T],axis=1)
 P=np.eye(n)-X@np.linalg.pinv(X)
 Ys=np.array([list(t>c) for c in t[9:-10]]+ [list(np.maximum(0,t-c)) for c in t[9:-10]],dtype=float)@P
 Ys/=np.linalg.norm(Ys,axis=1,keepdims=True)
 obs=np.max(np.abs(Ys@y))
 np.testing.assert_allclose(obs**2,s[0]-min(s[3:5]),rtol=1e-11)
 if name=='WWE': assert np.array_equal(t,np.arange(1979,2024))
 for size in (1,3,5,8):
  i=(rng.integers(n,size=(40000,(n+size-1)//size,1))+np.arange(size))%n
  z=(e[0][i].reshape(40000,-1)[:,:n]);stat=np.max(np.abs(z@Ys.T),axis=1)
  print('p step-or-hinge',size,(1+np.sum(stat>=obs))/40001)
