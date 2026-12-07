import contextlib,io
with contextlib.redirect_stdout(io.StringIO()):
 import covariance as a
import numpy as np
from scipy.linalg import solve
from scipy.optimize import brentq
from scipy.stats import chi2,norm
V=np.diag(a.si**2)
B=np.zeros((12,12))
for j in range(4):
 I=3*j;s=min(a.se[j])**2
 B[I:I+3,I:I+3]=s*(np.ones((3,3))-np.eye(3))
def proj(f,X):
 A=V+f*B
 s=solve(A,X,assume_a='pos')
 cov=np.linalg.inv(X.T@s)
 b=cov@(s.T@a.y)
 e=a.y-X@b
 Q=a.y@solve(A,a.y,assume_a='pos')-e@solve(A,e,assume_a='pos')
 return b,cov,Q
for k in [4,2]:
 print('shared fraction at nominal p=.05 df='+str(k),brentq(lambda f:chi2.sf(proj(f,a.X[:,:k])[2],k)-.05,0,.95))
print('shared fraction at youngest group CI reaches 1',brentq(lambda f:proj(f,a.X[:,:2])[0][0]+1.96*proj(f,a.X[:,:2])[1][0,0]**.5,0,.95))
f=.5
b,c,Q=proj(f,a.X)
assert abs(chi2.sf(Q,4)-.28405037389494)<1e-10
rng=np.random.default_rng(75888)
for g in [0,.1,.25]:
 S=(1-g)*(V+f*B)+g*np.outer(a.si,a.si)
 totals=np.zeros(4,dtype=int)
 L=np.linalg.cholesky(S)
 for m in range(200):
  Y=(rng.standard_normal((5000,12))@L.T<0).reshape(-1,4,3)
  for k,Q in enumerate([[0,1,2],[0,1],[0,2],[1,2]]):
   totals[k]+=Y[:,:,Q].all(axis=(1,2)).sum()
 out=np.array([a.global_signs(f,g,k) for k in [[0,1,2],[0,1],[0,2],[1,2]]])
 K=1e6
 assert max(abs(totals/K-out)/np.sqrt(out*(1-out)/K))<4
 print('gaussian replay',g,totals/K,out)
